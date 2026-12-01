-- The table the survival analyses read: one row per patient eligible for the primary analysis
-- (plan sections 3, 5 and 6). crcbpc.design.build_analysis_cohort() runs this file after the cohort
-- rules, with $entry_shift_days set by design check D2: 0, so patients enter at their first NGS
-- report; or 730, if BPC in effect required two years' survival after sequencing.
CREATE OR REPLACE TABLE analysis_cohort AS
WITH base AS (
    SELECT
        c.record_id,
        c.genotype,
        f.dx_cpt_rep_days AS report_day,
        -- Entry, in days from diagnosis. No shift: follow_up's entry (a report before diagnosis
        -- enters at day 0). A shift: the report itself plus the shift, as D2 says.
        CASE
            WHEN $entry_shift_days = 0 THEN u.entry_day
            ELSE f.dx_cpt_rep_days + $entry_shift_days
        END AS entry_day,
        u.exit_day,
        u.event                  -- 1 = died, 0 = censored
    FROM cohort AS c
    JOIN first_report AS f ON f.record_id = c.record_id
    JOIN follow_up AS u ON u.record_id = c.record_id
    WHERE c.excluded_at IS NULL
)
SELECT
    *,
    -- Time at risk only if follow-up ends after entry. With no shift, cohort rule 9 already made
    -- that true for everyone. With a shift, a patient whose follow-up ends by report + 730 days
    -- has none: they are kept here, marked, and counted.
    exit_day > entry_day AS in_analysis
FROM base;
