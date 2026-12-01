-- The analysis cohort rebuilt from the OMOP tables alone (plan section 4d): a cohort definition in
-- the style OHDSI's tools write. It reads only the six cdm tables and the concept map, which stands in
-- for OMOP's vocabulary tables, so it would run unchanged on any OMOP database holding these patients.
-- crcbpc.omop.build_omop_cohort() runs it after 07_omop.sql; cohort_agreement() then checks it,
-- patient for patient, against the cohort the analysis uses.
CREATE SCHEMA IF NOT EXISTS results;

-- Concept sets: the codes each rule looks for, by name.
CREATE OR REPLACE TABLE results.concept_set AS
SELECT 'colorectal cancer' AS concept_set, concept_id FROM omop_concept_map WHERE domain = 'condition'
UNION ALL
SELECT source_value, concept_id FROM omop_concept_map
WHERE domain = 'measurement' AND source_value IN ('KRAS', 'NRAS', 'BRAF V600E')
UNION ALL
SELECT 'detected', concept_id FROM omop_concept_map WHERE domain = 'value' AND source_value = 'Detected';

-- The cohort, in OHDSI's cohort-table layout. Index event: a colorectal cancer diagnosis. A person
-- belongs while observed, and observation starts at the first NGS report (section 4d), so delayed
-- entry comes from the data model, not from anything written here.
CREATE OR REPLACE TABLE results.cohort AS
SELECT DISTINCT
    1 AS cohort_definition_id,
    o.person_id AS subject_id,
    o.observation_period_start_date AS cohort_start_date,
    o.observation_period_end_date AS cohort_end_date
FROM cdm.observation_period AS o
JOIN cdm.condition_occurrence AS c ON c.person_id = o.person_id
WHERE c.condition_concept_id IN (SELECT concept_id FROM results.concept_set WHERE concept_set = 'colorectal cancer');

-- What the passes read, measured from diagnosis in days: the dates' differences, so the anchor
-- (17.3) cancels out. Genotype comes from the three tests, in section 4a's order.
CREATE OR REPLACE TABLE results.analysis_cohort AS
WITH
diagnosis AS (
    SELECT person_id, min(condition_start_date) AS dx_date
    FROM cdm.condition_occurrence
    WHERE condition_concept_id IN (SELECT concept_id FROM results.concept_set WHERE concept_set = 'colorectal cancer')
    GROUP BY person_id
),
tests AS (       -- per person and test: was it done, and was it detected?
    SELECT m.person_id, s.concept_set AS test,
           bool_or(m.value_as_concept_id IN (SELECT concept_id FROM results.concept_set WHERE concept_set = 'detected')) AS detected
    FROM cdm.measurement AS m
    JOIN results.concept_set AS s ON s.concept_id = m.measurement_concept_id AND s.concept_set IN ('KRAS', 'NRAS', 'BRAF V600E')
    GROUP BY m.person_id, s.concept_set
),
genotype AS (
    SELECT person_id,
           CASE
               WHEN count(*) < 3 THEN NULL                                      -- a test is missing: not assignable
               WHEN bool_or(detected AND test IN ('KRAS', 'NRAS')) THEN 'RAS-mutant'  -- first, as in section 4a
               WHEN bool_or(detected AND test = 'BRAF V600E') THEN 'BRAF V600E'
               ELSE 'Wild type'
           END AS genotype
    FROM tests
    GROUP BY person_id
)
SELECT
    p.person_source_value AS record_id,
    g.genotype,
    co.cohort_start_date - d.dx_date AS entry_day,
    co.cohort_end_date - d.dx_date AS exit_day,
    CASE WHEN x.death_date = co.cohort_end_date THEN 1 ELSE 0 END AS event,   -- death ends follow-up
    TRUE AS in_analysis
FROM results.cohort AS co
JOIN cdm.person AS p ON p.person_id = co.subject_id
JOIN diagnosis AS d ON d.person_id = co.subject_id
LEFT JOIN genotype AS g ON g.person_id = co.subject_id
LEFT JOIN cdm.death AS x ON x.person_id = co.subject_id
WHERE co.cohort_definition_id = 1;

-- S2 from the OMOP tables: first-line treatment starts on the earliest drug exposure on or after
-- diagnosis. (The SQL build orders regimens by their number within the cancer; the two agree when
-- the numbers follow the dates, which cohort_agreement() checks.) Time is counted from that start.
CREATE OR REPLACE TABLE results.s2_cohort AS
WITH
diagnosis AS (
    SELECT person_id, min(condition_start_date) AS dx_date
    FROM cdm.condition_occurrence
    WHERE condition_concept_id IN (SELECT concept_id FROM results.concept_set WHERE concept_set = 'colorectal cancer')
    GROUP BY person_id
),
first_line AS (
    SELECT e.person_id, min(e.drug_exposure_start_date) AS start_date
    FROM cdm.drug_exposure AS e
    JOIN diagnosis AS d ON d.person_id = e.person_id
    WHERE e.drug_exposure_start_date >= d.dx_date
    GROUP BY e.person_id
)
SELECT
    a.record_id,
    a.genotype,
    f.start_date - d.dx_date AS start_day,
    CASE WHEN co.cohort_start_date < f.start_date THEN 0 ELSE co.cohort_start_date - f.start_date END AS entry_day,
    co.cohort_end_date - f.start_date AS exit_day,
    a.event,
    (CASE WHEN co.cohort_start_date < f.start_date THEN 0 ELSE co.cohort_start_date - f.start_date END)
        < co.cohort_end_date - f.start_date AS in_analysis                     -- entry before exit
FROM results.cohort AS co
JOIN cdm.person AS p ON p.person_id = co.subject_id
JOIN results.analysis_cohort AS a ON a.record_id = p.person_source_value
JOIN diagnosis AS d ON d.person_id = co.subject_id
JOIN first_line AS f ON f.person_id = co.subject_id
WHERE co.cohort_definition_id = 1;
