-- MSI/MMR status for secondary analysis S1 (plan section 4b), from the pathology reports.
-- crcbpc.msi.build_msi_mmr() runs this file, after the cohort rules (02_cohort_rules.sql).
--
-- MSI (microsatellite instability) is read by PCR; MMR (mismatch repair) by staining four proteins.
-- The two tests answer one question, so a result from either can place a tumor.

-- Every result label the variable synopsis lists, word for word, and what it says. Labels are
-- matched whole: a search for the word "deficient" would also find the proficient label, which
-- says "No evidence of deficient mismatch repair". crcbpc.msi stops if the data hold a label
-- that isn't listed here, rather than guess what it means.
CREATE OR REPLACE TABLE msi_mmr_label AS
SELECT * FROM (VALUES
    ('MSI', 'MSI-H: HIGH', 'MSI-H/dMMR'),
    ('MSI', 'MSS: STABLE', 'MSS/pMMR'),
    ('MSI', 'MSI-L: LOW or instability in < 30% of microsatellite markers', 'MSS/pMMR'),
    ('MSI', 'Indeterminate/Not stated', 'Indeterminate'),
    ('MMR', 'Loss of nuclear expression of one or more MMR proteins; deficient mismatch repair', 'MSI-H/dMMR'),
    ('MMR', 'No loss of nuclear expression of MMR proteins: No evidence of deficient mismatch repair '
            || '(low probability of MSI-H): proficient', 'MSS/pMMR'),
    ('MMR', 'Indeterminate/Not stated', 'Indeterminate')
) AS t(test, label, reading);

-- Reports with at least one colorectal specimen. UNPIVOT turns the 45 specimen columns into rows,
-- one per filled column, so every specimen is checked, not just the first.
CREATE OR REPLACE TABLE colorectal_report AS
SELECT DISTINCT record_id, path_proc_number, path_rep_number
FROM (UNPIVOT raw_pathology ON COLUMNS('^path_ca_type\d+$') INTO NAME specimen VALUE ca_type)
WHERE trim(ca_type) IN ('Colon Cancer', 'Colon/Rectum Cancer', 'Rectum and Rectosigmoid Cancer');

-- One row per result on a colorectal report. A report holds up to three MSI and three MMR results,
-- and each has its OWN report date: msi_result_2 goes with msi_prepaint_2, never with msi_prepaint.
CREATE OR REPLACE TABLE msi_mmr_result AS
WITH slot AS (
    SELECT record_id, path_proc_number, path_rep_number,
           'MSI' AS test, 1 AS slot, msi_result AS label, msi_prepaint AS dob_result_days FROM raw_pathology
    UNION ALL SELECT record_id, path_proc_number, path_rep_number, 'MSI', 2, msi_result_2, msi_prepaint_2 FROM raw_pathology
    UNION ALL SELECT record_id, path_proc_number, path_rep_number, 'MSI', 3, msi_result_3, msi_prepaint_3 FROM raw_pathology
    UNION ALL SELECT record_id, path_proc_number, path_rep_number, 'MMR', 1, mmr_result, mmr_prepaint FROM raw_pathology
    UNION ALL SELECT record_id, path_proc_number, path_rep_number, 'MMR', 2, mmr_result_2, mmr_prepaint_2 FROM raw_pathology
    UNION ALL SELECT record_id, path_proc_number, path_rep_number, 'MMR', 3, mmr_result_3, mmr_prepaint_3 FROM raw_pathology
)
SELECT
    s.record_id, s.path_proc_number, s.path_rep_number, s.test, s.slot,
    trim(s.label) AS label,
    l.reading,                      -- blank if the label isn't in msi_mmr_label
    s.dob_result_days,              -- days from birth to this result's report
    f.dob_cpt_report_days,          -- days from birth to the first sequencing report
    -- Reported on or before the first sequencing report. A blank date on either side isn't known to
    -- be, so FALSE: the result is used only by SA9, which takes every test whatever its date.
    coalesce(s.dob_result_days <= f.dob_cpt_report_days, FALSE) AS by_first_report
FROM slot AS s
JOIN colorectal_report AS c
  ON c.record_id = s.record_id AND c.path_proc_number = s.path_proc_number AND c.path_rep_number = s.path_rep_number
LEFT JOIN msi_mmr_label AS l ON l.test = s.test AND l.label = trim(s.label)
LEFT JOIN first_report AS f ON f.record_id = s.record_id
WHERE nullif(trim(s.label), '') IS NOT NULL;

-- One row per patient eligible for the primary analysis: whom S1 leaves out, and their status.
CREATE OR REPLACE TABLE msi_mmr AS
WITH
bpc_cancers AS (
    SELECT record_id, count(*) AS n
    FROM raw_cancer
    WHERE trim(redcap_ca_index) = 'Yes'
    GROUP BY record_id
),
-- Another colorectal primary: its pathology reports could be mistaken for the index cancer's.
other_colorectal AS (
    SELECT DISTINCT record_id
    FROM raw_cancer_other
    WHERE trim(ca_type) IN ('Colon Cancer', 'Colon/Rectum Cancer', 'Rectum and Rectosigmoid Cancer')
),
-- count(*) FILTER (WHERE ...) counts only the rows that pass its own test.
counts AS (
    SELECT
        record_id,
        count(*) FILTER (WHERE by_first_report AND reading = 'MSI-H/dMMR') AS n_high,
        count(*) FILTER (WHERE by_first_report AND reading = 'MSS/pMMR') AS n_stable,
        count(*) FILTER (WHERE reading = 'MSI-H/dMMR') AS n_high_any_time,
        count(*) FILTER (WHERE reading = 'MSS/pMMR') AS n_stable_any_time
    FROM msi_mmr_result
    GROUP BY record_id
),
base AS (
    SELECT
        c.record_id,
        c.genotype,
        coalesce(b.n, 0) <= 1 AS r_one_bpc_cancer,
        o.record_id IS NULL AS r_no_other_colorectal,
        -- A patient with no colorectal results has no counts row: 0 of each, so Unknown below.
        coalesce(k.n_high, 0) AS n_high,
        coalesce(k.n_stable, 0) AS n_stable,
        coalesce(k.n_high_any_time, 0) AS n_high_any_time,
        coalesce(k.n_stable_any_time, 0) AS n_stable_any_time
    FROM cohort AS c
    LEFT JOIN bpc_cancers AS b ON b.record_id = c.record_id
    LEFT JOIN other_colorectal AS o ON o.record_id = c.record_id
    LEFT JOIN counts AS k ON k.record_id = c.record_id
    WHERE c.excluded_at IS NULL
)
SELECT
    record_id,
    genotype,
    r_one_bpc_cancer,
    r_no_other_colorectal,
    CASE
        WHEN NOT r_one_bpc_cancer THEN 'one_bpc_cancer'
        WHEN NOT r_no_other_colorectal THEN 'no_other_colorectal'
    END AS excluded_at,                  -- NULL = in S1
    -- Primary S1: results reported by the first sequencing report. A high result is checked first,
    -- so a tumor with both kinds (discordant) is MSI-H/dMMR. No result, or indeterminate only: Unknown.
    CASE
        WHEN n_high > 0 THEN 'MSI-H/dMMR'
        WHEN n_stable > 0 THEN 'MSS/pMMR'
        ELSE 'Unknown'
    END AS msi_mmr,
    n_high > 0 AND n_stable > 0 AS f_discordant,
    -- SA9: every result, whatever its date.
    CASE
        WHEN n_high_any_time > 0 THEN 'MSI-H/dMMR'
        WHEN n_stable_any_time > 0 THEN 'MSS/pMMR'
        ELSE 'Unknown'
    END AS msi_mmr_any_time,
    n_high_any_time > 0 AND n_stable_any_time > 0 AS f_discordant_any_time
FROM base;

-- S1's own flow steps. Keep this list and the CASE above in the same order.
CREATE OR REPLACE TABLE s1_steps AS
SELECT * FROM (VALUES
    (1, 'one_bpc_cancer', 'Only one BPC Project cancer'),
    (2, 'no_other_colorectal', 'No other colorectal cancer in the non-index file')
) AS t(step, name, label);
