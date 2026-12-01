-- Covariates for the adjusted analyses (plan section 4c): one row per patient eligible for the
-- primary analysis. crcbpc.covariates.build_covariates() runs this file, after the cohort rules.
--
-- Values are tidied (trim) and recoded where the plan says so, but nothing is filled in: a value
-- the model can't use stays blank, and crcbpc.covariates counts the blanks (plan section 9).
CREATE OR REPLACE TABLE covariates AS
WITH base AS (
    SELECT
        c.record_id,
        c.genotype,
        k.age_dx,
        trim(p.naaccr_sex_code) AS sex_reported,
        trim(p.institution) AS center,
        trim(k.crc_type) AS crc_type,
        -- Year of diagnosis: the release has no such variable. Birth year plus age at diagnosis, with
        -- 0.5 for a birthday assumed at mid-year, so the result is right to within about a year.
        -- If the birth year is withheld: the year of sequencing (text in the release) minus the wait
        -- from diagnosis to the first report, with 0.5 for a mid-year sequencing date. Blank if that
        -- is withheld too.
        CASE
            WHEN p.birth_year IS NOT NULL
                THEN CAST(floor(p.birth_year + 0.5 + k.dob_ca_dx_days / 365.25) AS INTEGER)
            ELSE CAST(floor(TRY_CAST(trim(f.cpt_seq_date) AS INTEGER) + 0.5
                            - f.dx_cpt_rep_days / 365.25) AS INTEGER)
        END AS dx_year,
        p.birth_year IS NOT NULL AS from_birth_year,
        trim(p.race_ethnicity) AS race_ethnicity,
        f.dx_cpt_rep_mos,
        trim(f.sample_type) AS sample_type
    FROM cohort AS c
    JOIN index_cancer AS k ON k.record_id = c.record_id
    JOIN raw_patient AS p ON p.record_id = c.record_id
    JOIN first_report AS f ON f.record_id = c.record_id
    WHERE c.excluded_at IS NULL
)
SELECT
    record_id,
    genotype,
    age_dx,
    -- Sex for modeling: Male or Female. The other categories are expected to be very rare, so the
    -- plan treats them as missing for modeling; sex_reported keeps what the file says.
    CASE WHEN sex_reported IN ('Male', 'Female') THEN sex_reported END AS sex,
    sex_reported,
    CASE WHEN center IN ('DFCI', 'MSK', 'VICC') THEN center END AS center,
    CASE WHEN crc_type IN ('Left colon', 'Right colon', 'Rectal', 'Other') THEN crc_type END AS location,
    dx_year,
    CASE WHEN dx_year IS NOT NULL THEN
        CASE WHEN from_birth_year THEN 'birth year' ELSE 'sequencing year' END
    END AS dx_year_source,       -- the plan reports how many were dated each way
    CASE
        WHEN dx_year <= 2012 THEN '2012 or earlier'
        WHEN dx_year <= 2015 THEN '2013-2015'
        WHEN dx_year <= 2018 THEN '2016-2018'
    END AS year_band,            -- blank if the year is blank, or after 2018 (a test checks there are none)
    race_ethnicity,              -- descriptive only
    dx_cpt_rep_mos,              -- descriptive only
    sample_type                  -- descriptive only
FROM base;
