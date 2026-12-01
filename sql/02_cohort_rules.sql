-- Cohort rules (plan sections 4 and 4a), applied to the raw tables made by crcbpc.db.load.
-- crcbpc.cohort.build_cohort() runs this file.
--
-- Every rule column is TRUE or FALSE, never NULL. In SQL a comparison with a missing
-- value gives NULL, and WHERE drops NULL rows without a word. So each rule says what
-- a missing value means, in a comment beside it.
--
-- Columns starting r_ are rules: failing one excludes the patient. Columns starting f_
-- are flags: the plan keeps these patients but counts them.

-- The index cancer: the patient's first BPC Project cancer (lowest ca_seq).
CREATE OR REPLACE TABLE index_cancer AS
SELECT *
FROM raw_cancer
WHERE trim(redcap_ca_index) = 'Yes'
QUALIFY row_number() OVER (PARTITION BY record_id ORDER BY ca_seq) = 1;

-- How many genes each panel reads, for the second tie-break below.
CREATE OR REPLACE TABLE panel_size AS
SELECT panel, count(DISTINCT gene) AS n_genes
FROM raw_panel_gene
GROUP BY panel;

-- The first sequencing report for the index cancer (plan section 4, "NGS sample used").
-- The join needs record_id AND ca_seq: a report for the patient's other cancer doesn't count.
-- A test linked to two cancers may be listed once for each; the join keeps only the row for
-- the index cancer, so the test is never counted twice.
CREATE OR REPLACE TABLE first_report AS
SELECT
    r.*,
    g.n_genes,
    count(*) OVER (PARTITION BY r.record_id) AS n_reports,       -- reports for the index cancer
    count(*) OVER (PARTITION BY r.record_id)
      - count(r.dx_cpt_rep_days) OVER (PARTITION BY r.record_id) AS n_time_missing  -- count(x) skips blanks
FROM index_cancer AS c
JOIN raw_report AS r ON r.record_id = c.record_id AND r.ca_seq = c.ca_seq
LEFT JOIN panel_size AS g ON g.panel = r.cpt_seq_assay_id
QUALIFY row_number() OVER (
    PARTITION BY r.record_id
    ORDER BY r.dx_cpt_rep_days ASC NULLS LAST,   -- 1. the earliest report; a withheld time goes last
             g.n_genes DESC NULLS LAST,          -- 2. same day: the panel that reads the most genes
             r.cpt_number ASC                    -- 3. still tied: the lowest test number
) = 1;

-- Entry, exit and outcome, in days from diagnosis of the index cancer (plan sections 3 and 4).
-- A blank stays blank here; the rules below say what a blank means, and count it.
CREATE OR REPLACE TABLE follow_up AS
WITH base AS (
    SELECT
        c.record_id, f.dx_cpt_rep_days, c.age_dx, c.tt_os_dx_days, c.os_dx_status,
        -- The age-89 rule. BPC withholds a redacted patient's survival time when it would reveal an
        -- age over 89. If their age at diagnosis is known, they were alive at 89: censor them there.
        coalesce(trim(p.redacted) = 'Yes' AND c.tt_os_dx_days IS NULL AND c.age_dx IS NOT NULL,
                 FALSE) AS censored_at_89
    FROM index_cancer AS c
    JOIN raw_patient AS p ON p.record_id = c.record_id
    LEFT JOIN first_report AS f ON f.record_id = c.record_id
)
SELECT
    record_id,
    -- A report before diagnosis enters at day 0. Not greatest(x, 0): DuckDB's greatest() skips
    -- blanks, so a withheld report time would silently become entry at diagnosis.
    CASE WHEN dx_cpt_rep_days < 0 THEN 0 ELSE dx_cpt_rep_days END AS entry_day,
    CASE WHEN censored_at_89 THEN (89 - age_dx) * 365.25 ELSE tt_os_dx_days END AS exit_day,
    CASE WHEN censored_at_89 THEN 0 ELSE os_dx_status END AS event,     -- 1 = died, 0 = censored
    censored_at_89
FROM base;

-- The first sample's calls, with the codons each protein change spans: "p.G12D" spans 12 to 12,
-- "p.G12_G13del" 12 to 13. A one-codon change has no end, so it ends where it starts. The genotype
-- groups below read this table, and so does SA4 (sql/06_secondary.sql).
CREATE OR REPLACE TABLE first_calls AS
SELECT
    f.record_id,
    m.Hugo_Symbol AS gene,
    m.Variant_Classification AS variant_class,
    trim(m.HGVSp_Short) AS protein_change,
    CAST(nullif(regexp_extract(trim(m.HGVSp_Short), '^p\.[A-Z*](\d+)', 1), '') AS INTEGER) AS codon_from,
    CAST(nullif(regexp_extract(trim(m.HGVSp_Short), '^p\.[A-Z*]\d+_[A-Z*](\d+)', 1), '') AS INTEGER) AS codon_end
FROM first_report AS f
JOIN raw_mutation AS m ON m.Tumor_Sample_Barcode = f.cpt_genie_sample_id;

-- Qualifying RAS variants (plan section 4a): KRAS or NRAS, a counted variant class, and a span that
-- includes a listed codon. A protein change the pattern can't read gives no codon, so it never
-- qualifies. The genotype groups below use this table, and so do the OMOP measurements (07_omop.sql).
CREATE OR REPLACE TABLE ras_calls AS
WITH ras_codon AS (
    SELECT * FROM (VALUES (12), (13), (59), (61), (117), (146)) AS t(codon)
)
SELECT DISTINCT c.record_id, c.gene, c.protein_change
FROM first_calls AS c
JOIN ras_codon AS k ON k.codon BETWEEN c.codon_from AND coalesce(c.codon_end, c.codon_from)
WHERE c.gene IN ('KRAS', 'NRAS')
  AND c.variant_class IN ('Missense_Mutation', 'In_Frame_Del', 'In_Frame_Ins');

-- Genotype group, from the first report's mutation calls (plan section 4a).
-- Every first report gets a row: the query starts from first_report and LEFT joins what the calls
-- show, so a sample with no calls at all is kept, as wild type if its panel reads all three genes.
CREATE OR REPLACE TABLE genotype AS
WITH
-- Panels that read KRAS, NRAS and BRAF, checked gene by gene from the gene-panel files.
-- (If the real genomic files include a codon-level coverage file, plan 4a uses that instead.)
full_panel AS (
    SELECT panel
    FROM raw_panel_gene
    WHERE gene IN ('KRAS', 'NRAS', 'BRAF')
    GROUP BY panel
    HAVING count(DISTINCT gene) = 3
),
ras AS (
    SELECT DISTINCT record_id FROM ras_calls
),
v600e AS (
    SELECT DISTINCT record_id
    FROM first_calls
    WHERE gene = 'BRAF' AND protein_change = 'p.V600E'
)
SELECT
    f.record_id,
    f.cpt_genie_sample_id,
    a.panel IS NOT NULL AS reads_all_three,
    r.record_id IS NOT NULL AS ras_mutant,
    v.record_id IS NOT NULL AS braf_v600e,
    CASE
        WHEN a.panel IS NULL THEN NULL                -- the panel can't rule a variant out: not assignable
        WHEN r.record_id IS NOT NULL THEN 'RAS-mutant'  -- first, so a tumor with both is RAS-mutant
        WHEN v.record_id IS NOT NULL THEN 'BRAF V600E'
        ELSE 'Wild type'
    END AS genotype
FROM first_report AS f
LEFT JOIN full_panel AS a ON a.panel = f.cpt_seq_assay_id
LEFT JOIN ras AS r ON r.record_id = f.record_id
LEFT JOIN v600e AS v ON v.record_id = f.record_id;

-- One row per patient: TRUE = passes the rule.
CREATE OR REPLACE TABLE cohort_rules AS
SELECT
    p.record_id,
    c.ca_seq,
    f.cpt_genie_sample_id,
    g.genotype,
    -- No BPC Project cancer at all: fails.
    c.record_id IS NOT NULL AS r_index_cancer,
    -- Missing stage: not known to be stage IV, so fails.
    coalesce(trim(c.stage_dx) = 'Stage IV', FALSE) AS r_stage_iv,
    -- Missing histology: not a clear mismatch, so passes. trim() because the synopsis
    -- shows "Squamous cell " with a trailing space.
    coalesce(trim(c.ca_hist_adeno_squamous) NOT IN ('Squamous cell', 'Small cell carcinoma', 'Sarcoma'),
             TRUE) AS r_histology,
    -- Missing (withheld) age passes here: r_entry_known below excludes it.
    coalesce(c.age_dx >= 18, TRUE) AS r_age_18,
    -- Appendix is ICD-O-3 site C18.1. Letters and digits only, so "C18.1", "C181" and
    -- "C18.1 Appendix" all match. Missing site: passes.
    coalesce(NOT regexp_replace(upper(c.ca_d_site), '[^A-Z0-9]', '', 'g') LIKE 'C181%', TRUE) AS r_not_appendix,
    -- No report for the index cancer: fails. (A withheld report time is the next rule.)
    f.record_id IS NOT NULL AS r_has_report,
    -- Entry time unknown: the first report's time or the age at diagnosis is withheld (plan section 3).
    f.dx_cpt_rep_days IS NOT NULL AND c.age_dx IS NOT NULL AS r_entry_known,
    -- Exit unknown: survival time or status missing, and not covered by the age-89 rule.
    u.exit_day IS NOT NULL AND u.event IS NOT NULL AS r_exit_known,
    -- The first report came back before follow-up ended. BPC's two flags, then the times themselves,
    -- which also catch a report after an age-89 censoring time. A missing flag: the times decide.
    NOT coalesce(f.cpt_report_post_death = 1 OR f.cpt_report_post_last_alive = 1, FALSE)
        AND coalesce(u.entry_day < u.exit_day, FALSE) AS r_entry_before_exit,
    -- Genotype not assignable: the first report's panel doesn't read KRAS, NRAS and BRAF, or has no
    -- panel file. Its calls aren't used either, so the panel alone decides (plan section 4a).
    g.genotype IS NOT NULL AS r_genotype_assignable,
    -- Flag: the first report is a test linked to more than one cancer. Missing count: not flagged.
    coalesce(f.cpt_n_ca_seq > 1, FALSE) AS f_multi_cancer_test,
    -- Flag: the first report's time is known, but another report's is withheld, so that one
    -- was ranked last without knowing whether it came first.
    coalesce(f.n_time_missing > 0 AND f.dx_cpt_rep_days IS NOT NULL, FALSE) AS f_unranked_report,
    -- Flag: the first report came back before diagnosis, so the patient enters at day 0.
    coalesce(f.dx_cpt_rep_days < 0, FALSE) AS f_entry_before_dx,
    -- Flag: censored at age 89 (plan section 3).
    coalesce(u.censored_at_89, FALSE) AS f_censored_at_89,
    -- Flag: a RAS variant and BRAF V600E together. Counted as RAS-mutant; SA3 leaves them out.
    coalesce(g.ras_mutant AND g.braf_v600e, FALSE) AS f_co_mutant
FROM raw_patient AS p
LEFT JOIN index_cancer AS c ON c.record_id = p.record_id
LEFT JOIN first_report AS f ON f.record_id = p.record_id
LEFT JOIN follow_up AS u ON u.record_id = p.record_id
LEFT JOIN genotype AS g ON g.record_id = p.record_id;

-- The flow-diagram steps, in the order of the plan's section 4 table.
-- Keep this list and the CASE below in the same order: a test checks they match.
CREATE OR REPLACE TABLE cohort_steps AS
SELECT * FROM (VALUES
    (1, 'index_cancer', 'Has a BPC Project cancer'),
    (2, 'stage_iv', 'Stage IV at diagnosis'),
    (3, 'histology', 'Not squamous, small cell or sarcoma'),
    (4, 'age_18', 'Age 18 or older at diagnosis'),
    (5, 'not_appendix', 'Primary site not the appendix'),
    (6, 'has_report', 'Index cancer has a sequencing report'),
    (7, 'entry_known', 'Entry time known: report time and age not withheld'),
    (8, 'exit_known', 'Survival time and status known, or censored at age 89'),
    (9, 'entry_before_exit', 'First report back before follow-up ended'),
    (10, 'genotype_assignable', 'Genotype assignable: panel reads KRAS, NRAS and BRAF')
) AS t(step, name, label);

-- The flags, with labels. A test checks that this list names every f_ column.
CREATE OR REPLACE TABLE cohort_flags AS
SELECT * FROM (VALUES
    ('multi_cancer_test', 'First report is a test linked to more than one cancer'),
    ('unranked_report', 'Another report has a withheld time, so it was ranked last'),
    ('entry_before_dx', 'First report came back before diagnosis, so entry is day 0'),
    ('censored_at_89', 'Survival time withheld, so censored at age 89'),
    ('co_mutant', 'RAS variant and BRAF V600E together, counted as RAS-mutant')
) AS t(name, label);

-- Each patient is counted at the FIRST rule they fail: CASE stops at the first WHEN that is true.
CREATE OR REPLACE TABLE cohort AS
SELECT
    *,
    CASE
        WHEN NOT r_index_cancer THEN 'index_cancer'
        WHEN NOT r_stage_iv THEN 'stage_iv'
        WHEN NOT r_histology THEN 'histology'
        WHEN NOT r_age_18 THEN 'age_18'
        WHEN NOT r_not_appendix THEN 'not_appendix'
        WHEN NOT r_has_report THEN 'has_report'
        WHEN NOT r_entry_known THEN 'entry_known'
        WHEN NOT r_exit_known THEN 'exit_known'
        WHEN NOT r_entry_before_exit THEN 'entry_before_exit'
        WHEN NOT r_genotype_assignable THEN 'genotype_assignable'
    END AS excluded_at           -- NULL = passes every rule so far
FROM cohort_rules;
