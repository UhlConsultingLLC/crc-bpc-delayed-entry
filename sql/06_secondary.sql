-- What the secondary and sensitivity analyses need (plan sections 7 and 8), one row per patient.
-- crcbpc.secondary.build_secondary() and R/cohort.R's build_secondary() run this file after the
-- analysis cohort (05_analysis_cohort.sql) and MSI/MMR status (03_msi_mmr.sql).

-- BRAF exons 11 and 15 as codons of the BRAF protein (transcript NM_004333). The mutation file names
-- a protein change, not an exon, so the exon is read from the codons the change spans. A codon split
-- between two exons (478, 581) counts as in the exon.
CREATE OR REPLACE TABLE braf_exon AS
SELECT * FROM (VALUES (11, 439, 478), (15, 581, 620)) AS t(exon, codon_from, codon_to);

-- SA4: tumors with another qualifying BRAF variant in exon 11 or 15. Qualifying as in section 4a: a
-- counted variant class, on the first sample. p.V600E itself is not "another" variant.
CREATE OR REPLACE TABLE braf_other AS
SELECT
    c.record_id,
    string_agg(DISTINCT c.protein_change, ', ' ORDER BY c.protein_change) AS variants
FROM first_calls AS c
JOIN braf_exon AS e
  ON c.codon_from <= e.codon_to AND coalesce(c.codon_end, c.codon_from) >= e.codon_from
WHERE c.gene = 'BRAF'
  AND c.variant_class IN ('Missense_Mutation', 'In_Frame_Del', 'In_Frame_Ins')
  AND c.protein_change <> 'p.V600E'
GROUP BY c.record_id;

-- S2's first line: the index cancer's earliest regimen, by regimen_number_within_cancer, that starts
-- on or after the diagnosis day. Earlier-starting regimens are skipped, and so is one whose start is
-- withheld, since it can't be placed.
CREATE OR REPLACE TABLE first_line AS
SELECT
    r.record_id,
    r.regimen_number_within_cancer,
    r.dx_reg_start_int AS start_day,     -- days from diagnosis
    r.tt_os_g_days,                      -- days from this regimen's start to death or last known alive
    r.os_g_status
FROM index_cancer AS c
JOIN raw_regimen AS r ON r.record_id = c.record_id AND r.ca_seq = c.ca_seq
WHERE r.dx_reg_start_int >= 0
QUALIFY row_number() OVER (PARTITION BY r.record_id ORDER BY r.regimen_number_within_cancer) = 1;

-- S2's cohort: the patients in the primary analysis, with time measured from the first-line start.
-- It has the analysis cohort's columns (record_id, genotype, entry_day, exit_day, event, in_analysis),
-- so the same passes run on it.
CREATE OR REPLACE TABLE s2_cohort AS
WITH base AS (
    SELECT
        a.record_id,
        a.genotype,
        l.start_day,
        l.record_id IS NOT NULL AS r_first_line,
        -- Entry: the primary entry (the first report, or report + 730 days if D2 moved it), counted
        -- from the regimen start; a report before the start enters at day 0. Not greatest(x, 0),
        -- which would turn a blank into 0.
        CASE WHEN a.entry_day - l.start_day < 0 THEN 0 ELSE a.entry_day - l.start_day END AS entry_day,
        -- Exit: BPC's survival from the regimen start. For a patient censored at age 89, whose survival
        -- times are withheld, the same censoring day as the primary analysis, counted from the start.
        CASE WHEN u.censored_at_89 THEN a.exit_day - l.start_day ELSE l.tt_os_g_days END AS exit_day,
        CASE WHEN u.censored_at_89 THEN 0 ELSE l.os_g_status END AS event,
        -- Check: BPC's survival from the start should be survival from diagnosis minus the start day.
        coalesce(NOT u.censored_at_89 AND l.tt_os_g_days <> a.exit_day - l.start_day, FALSE) AS f_os_mismatch
    FROM analysis_cohort AS a
    JOIN follow_up AS u ON u.record_id = a.record_id
    LEFT JOIN first_line AS l ON l.record_id = a.record_id
    WHERE a.in_analysis
)
SELECT
    *,
    exit_day IS NOT NULL AND event IS NOT NULL AS r_survival_known,
    coalesce(entry_day < exit_day, FALSE) AS r_entry_before_exit,
    CASE
        WHEN NOT r_first_line THEN 'first_line'
        WHEN NOT (exit_day IS NOT NULL AND event IS NOT NULL) THEN 'survival_known'
        WHEN NOT coalesce(entry_day < exit_day, FALSE) THEN 'entry_before_exit'
    END AS excluded_at,
    -- In S2's passes: passes every S2 rule.
    r_first_line AND exit_day IS NOT NULL AND event IS NOT NULL AND coalesce(entry_day < exit_day, FALSE) AS in_analysis
FROM base;

-- S2's own flow steps. Keep this list and the CASE above in the same order.
CREATE OR REPLACE TABLE s2_steps AS
SELECT * FROM (VALUES
    (1, 'first_line', 'A regimen for the index cancer starting on or after diagnosis'),
    (2, 'survival_known', 'Survival from the regimen start known'),
    (3, 'entry_before_exit', 'First NGS report before follow-up ended')
) AS t(step, name, label);

-- Who each sensitivity analysis and S1 keep, one row per patient in the primary analysis.
CREATE OR REPLACE TABLE secondary AS
SELECT
    a.record_id,
    a.genotype,
    -- SA1: first report within 6 months of diagnosis (6 x 365.25 / 12 days); a report before
    -- diagnosis counts. The report day itself, not entry, which D2 may have moved.
    a.report_day <= 6 * 365.25 / 12 AS within_6_months,
    r.f_co_mutant AS co_mutant,                                -- SA3
    b.record_id IS NOT NULL AS braf_other,                     -- SA4 (removed from wild type only)
    b.variants AS braf_other_variants,
    -- SA7: "Adenocarcinoma" exactly. A blank is not known to be one, so SA7 leaves it out.
    coalesce(trim(c.ca_hist_adeno_squamous) = 'Adenocarcinoma', FALSE) AS adenocarcinoma,
    -- S1 (section 4b): NULL if S1 sets the patient aside; SA8 drops the discordant; SA9 uses any_time.
    CASE WHEN m.excluded_at IS NULL THEN m.msi_mmr END AS msi_mmr,
    CASE WHEN m.excluded_at IS NULL THEN m.f_discordant END AS discordant,
    CASE WHEN m.excluded_at IS NULL THEN m.msi_mmr_any_time END AS msi_mmr_any_time
FROM analysis_cohort AS a
JOIN cohort_rules AS r ON r.record_id = a.record_id
JOIN index_cancer AS c ON c.record_id = a.record_id
LEFT JOIN braf_other AS b ON b.record_id = a.record_id
LEFT JOIN msi_mmr AS m ON m.record_id = a.record_id
WHERE a.in_analysis;
