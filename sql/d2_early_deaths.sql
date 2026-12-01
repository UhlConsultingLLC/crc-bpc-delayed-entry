-- Design check D2's count (plan section 5): eligible patients who died less than two years (730 days,
-- passed in as the parameter two_years) after their first NGS report. It is counted from the report
-- itself, not from the entry day, which moves a report before diagnosis to day 0. Run after the
-- cohort rules, by crcbpc.design.early_deaths() and by the R build (R/cohort.R).
SELECT count(*) AS early_deaths
FROM cohort AS c
JOIN first_report AS f ON f.record_id = c.record_id
JOIN follow_up AS u ON u.record_id = c.record_id
WHERE c.excluded_at IS NULL
  AND u.event = 1
  AND u.exit_day - f.dx_cpt_rep_days < $two_years;
