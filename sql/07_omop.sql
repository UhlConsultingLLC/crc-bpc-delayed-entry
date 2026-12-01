-- The analysis cohort in the OMOP Common Data Model, version 5.4 (plan section 4d): six tables, in a
-- schema named cdm. crcbpc.omop.build_omop() runs this file after the analysis cohort, the covariates
-- (04_covariates.sql) and MSI/MMR status (03_msi_mmr.sql), with the concept map
-- (sql/omop_concepts.yml) loaded as the table omop_concept_map.
--
-- Dates. BPC gives intervals in days, never calendar dates; OMOP stores dates. So each patient's
-- diagnosis is placed on July 1 of their estimated year of diagnosis (covariates.dx_year), and every
-- other date is that date plus its interval. Intervals are exact, calendar dates approximate. An
-- interval that isn't a whole number of days (the age-89 censoring time) is rounded down.
CREATE SCHEMA IF NOT EXISTS cdm;

-- A concept from the map, or 0 ("no matching concept").
CREATE OR REPLACE MACRO omop_concept(d, v) AS
    coalesce((SELECT concept_id FROM omop_concept_map WHERE domain = d AND source_value = v), 0);

-- One row per patient mapped: an OMOP person_id, the anchor date, and the cohort's intervals.
-- A patient whose year of diagnosis is unknown has no anchor; they are left out and counted.
CREATE OR REPLACE TABLE omop_base AS
SELECT
    row_number() OVER (ORDER BY a.record_id) AS person_id,
    a.record_id, a.report_day, a.entry_day, a.exit_day, a.event, a.in_analysis,
    make_date(v.dx_year, 7, 1) AS dx_date,
    v.dx_year, c.age_dx, c.dob_ca_dx_days, c.ca_d_site, c.stage_dx, c.ca_seq,
    p.birth_year, p.naaccr_sex_code, p.race_ethnicity
FROM analysis_cohort AS a
JOIN covariates AS v ON v.record_id = a.record_id
JOIN index_cancer AS c ON c.record_id = a.record_id
JOIN raw_patient AS p ON p.record_id = a.record_id
WHERE v.dx_year IS NOT NULL;

CREATE OR REPLACE TABLE cdm.person AS
SELECT
    person_id,
    omop_concept('gender', trim(naaccr_sex_code)) AS gender_concept_id,
    -- A withheld birth year (age over 89) is estimated from the year of diagnosis and the age then.
    coalesce(birth_year, CAST(floor(dx_year + 0.5 - age_dx) AS INTEGER)) AS year_of_birth,
    NULL::INTEGER AS month_of_birth,
    NULL::INTEGER AS day_of_birth,
    NULL::TIMESTAMP AS birth_datetime,
    omop_concept('race', trim(race_ethnicity)) AS race_concept_id,
    omop_concept('ethnicity', trim(race_ethnicity)) AS ethnicity_concept_id,
    NULL::BIGINT AS location_id,
    NULL::BIGINT AS provider_id,
    NULL::BIGINT AS care_site_id,
    record_id AS person_source_value,           -- row-level: these tables never leave the local folder
    naaccr_sex_code AS gender_source_value,
    0 AS gender_source_concept_id,
    race_ethnicity AS race_source_value,
    0 AS race_source_concept_id,
    race_ethnicity AS ethnicity_source_value,
    0 AS ethnicity_source_concept_id
FROM omop_base;

-- Observed from the first NGS report (study entry) to death or last contact: delayed entry is part
-- of the data model, so an analysis that respects observation periods can't create immortal time.
-- A patient with no time at risk (possible only after D2's shift) gets no observation period.
CREATE OR REPLACE TABLE cdm.observation_period AS
SELECT
    person_id AS observation_period_id,
    person_id,
    dx_date + CAST(floor(entry_day) AS INTEGER) AS observation_period_start_date,
    dx_date + CAST(floor(exit_day) AS INTEGER) AS observation_period_end_date,
    omop_concept('type', 'Registry') AS period_type_concept_id
FROM omop_base
WHERE in_analysis;

-- The index cancer, by its ICD-O-3 site: letters and digits only, matched on the start of the code.
CREATE OR REPLACE TABLE cdm.condition_occurrence AS
WITH site AS (
    SELECT b.person_id, m.concept_id
    FROM omop_base AS b
    JOIN omop_concept_map AS m
      ON m.domain = 'condition' AND m.source_value <> 'other'
     AND regexp_replace(upper(b.ca_d_site), '[^A-Z0-9]', '', 'g')
         LIKE regexp_replace(upper(m.source_value), '[^A-Z0-9]', '', 'g') || '%'
)
SELECT
    b.person_id AS condition_occurrence_id,
    b.person_id,
    coalesce(s.concept_id, omop_concept('condition', 'other')) AS condition_concept_id,
    b.dx_date AS condition_start_date,
    NULL::TIMESTAMP AS condition_start_datetime,
    NULL::DATE AS condition_end_date,
    NULL::TIMESTAMP AS condition_end_datetime,
    omop_concept('type', 'Registry') AS condition_type_concept_id,
    0 AS condition_status_concept_id,
    NULL::VARCHAR AS stop_reason,
    NULL::BIGINT AS provider_id,
    NULL::BIGINT AS visit_occurrence_id,
    NULL::BIGINT AS visit_detail_id,
    b.ca_d_site AS condition_source_value,
    0 AS condition_source_concept_id,
    NULL::VARCHAR AS condition_status_source_value
FROM omop_base AS b
LEFT JOIN site AS s ON s.person_id = b.person_id;

-- Stage, the genotype tests on the first sample, and every dated MSI/MMR result.
CREATE OR REPLACE TABLE cdm.measurement AS
WITH
stage AS (       -- points at the diagnosis it describes
    SELECT person_id, omop_concept('stage', trim(stage_dx)) AS concept_id, dx_date AS d,
           NULL::INTEGER AS value_concept_id, stage_dx AS source_value, NULL::VARCHAR AS value_source,
           person_id AS event_id, omop_concept('field', 'condition_occurrence.condition_occurrence_id') AS event_field
    FROM omop_base
),
ras AS (         -- KRAS and NRAS: a qualifying variant (section 4a) detected or not, on the report day
    SELECT b.person_id, g.gene, string_agg(r.protein_change, ', ' ORDER BY r.protein_change) AS variants,
           b.dx_date + CAST(floor(b.report_day) AS INTEGER) AS d
    FROM omop_base AS b
    CROSS JOIN (VALUES ('KRAS'), ('NRAS')) AS g(gene)
    LEFT JOIN ras_calls AS r ON r.record_id = b.record_id AND r.gene = g.gene
    GROUP BY b.person_id, g.gene, b.dx_date, b.report_day
),
genes AS (
    SELECT person_id, omop_concept('measurement', gene) AS concept_id, d,
           omop_concept('value', CASE WHEN variants IS NULL THEN 'Not detected' ELSE 'Detected' END) AS value_concept_id,
           gene AS source_value, variants AS value_source, NULL::BIGINT AS event_id, NULL::INTEGER AS event_field
    FROM ras
    UNION ALL
    SELECT b.person_id, omop_concept('measurement', 'BRAF V600E'), b.dx_date + CAST(floor(b.report_day) AS INTEGER),
           omop_concept('value', CASE WHEN v.record_id IS NULL THEN 'Not detected' ELSE 'Detected' END),
           'BRAF V600E', CASE WHEN v.record_id IS NULL THEN NULL ELSE 'p.V600E' END, NULL, NULL
    FROM omop_base AS b
    LEFT JOIN (SELECT DISTINCT record_id FROM first_calls WHERE gene = 'BRAF' AND protein_change = 'p.V600E') AS v
      ON v.record_id = b.record_id
),
msi_mmr AS (     -- each result on a colorectal report, on its own date; an undated result is left out
    SELECT b.person_id, omop_concept('measurement', r.test) AS concept_id,
           b.dx_date + CAST(floor(r.dob_result_days - b.dob_ca_dx_days) AS INTEGER) AS d,
           omop_concept('value', r.label) AS value_concept_id, r.test AS source_value, r.label AS value_source,
           NULL::BIGINT AS event_id, NULL::INTEGER AS event_field
    FROM omop_base AS b
    JOIN msi_mmr_result AS r ON r.record_id = b.record_id
    WHERE r.dob_result_days IS NOT NULL AND b.dob_ca_dx_days IS NOT NULL
),
everything AS (
    SELECT * FROM stage UNION ALL SELECT * FROM genes UNION ALL SELECT * FROM msi_mmr
)
SELECT
    row_number() OVER (ORDER BY person_id, d, source_value, value_source) AS measurement_id,
    person_id,
    concept_id AS measurement_concept_id,
    d AS measurement_date,
    NULL::TIMESTAMP AS measurement_datetime,
    NULL::VARCHAR AS measurement_time,
    omop_concept('type', 'Registry') AS measurement_type_concept_id,
    0 AS operator_concept_id,
    NULL::DOUBLE AS value_as_number,
    value_concept_id AS value_as_concept_id,
    0 AS unit_concept_id,
    NULL::DOUBLE AS range_low,
    NULL::DOUBLE AS range_high,
    NULL::BIGINT AS provider_id,
    NULL::BIGINT AS visit_occurrence_id,
    NULL::BIGINT AS visit_detail_id,
    source_value AS measurement_source_value,
    0 AS measurement_source_concept_id,
    NULL::VARCHAR AS unit_source_value,
    0 AS unit_source_concept_id,
    value_source AS value_source_value,
    event_id AS measurement_event_id,
    event_field AS meas_event_field_concept_id
FROM everything;

-- One row per drug in each regimen for the index cancer, on the regimen's start day. BPC gives no
-- end for a single drug, so the end date is the start date, OMOP's convention when it is unknown.
-- A regimen whose start is withheld can't be dated, so it is left out and counted.
CREATE OR REPLACE TABLE cdm.drug_exposure AS
WITH drugs AS (
    SELECT b.person_id, r.regimen_number_within_cancer,
           b.dx_date + CAST(floor(r.dx_reg_start_int) AS INTEGER) AS d,
           trim(unnest(string_split(r.regimen_drugs, ','))) AS drug
    FROM omop_base AS b
    JOIN raw_regimen AS r ON r.record_id = b.record_id AND r.ca_seq = b.ca_seq
    WHERE r.dx_reg_start_int IS NOT NULL
)
SELECT
    row_number() OVER (ORDER BY person_id, regimen_number_within_cancer, drug) AS drug_exposure_id,
    person_id,
    omop_concept('drug', regexp_replace(lower(drug),
                 '\s+(hydrochloride|hcl|calcium|sodium|disodium|mesylate|tosylate|sulfate|citrate)$', '')) AS drug_concept_id,
    d AS drug_exposure_start_date,
    NULL::TIMESTAMP AS drug_exposure_start_datetime,
    d AS drug_exposure_end_date,
    NULL::TIMESTAMP AS drug_exposure_end_datetime,
    NULL::DATE AS verbatim_end_date,
    omop_concept('type', 'Registry') AS drug_type_concept_id,
    NULL::VARCHAR AS stop_reason,
    NULL::INTEGER AS refills,
    NULL::DOUBLE AS quantity,
    NULL::INTEGER AS days_supply,
    NULL::VARCHAR AS sig,
    0 AS route_concept_id,
    NULL::VARCHAR AS lot_number,
    NULL::BIGINT AS provider_id,
    NULL::BIGINT AS visit_occurrence_id,
    NULL::BIGINT AS visit_detail_id,
    drug AS drug_source_value,
    0 AS drug_source_concept_id,
    NULL::VARCHAR AS route_source_value,
    NULL::VARCHAR AS dose_unit_source_value
FROM drugs;

-- Deaths, on the day follow-up ends for a patient who died.
CREATE OR REPLACE TABLE cdm.death AS
SELECT
    person_id,
    dx_date + CAST(floor(exit_day) AS INTEGER) AS death_date,
    NULL::TIMESTAMP AS death_datetime,
    omop_concept('type', 'Registry') AS death_type_concept_id,
    0 AS cause_concept_id,
    NULL::VARCHAR AS cause_source_value,
    0 AS cause_source_concept_id
FROM omop_base
WHERE event = 1;
