# Statistical analysis plan v1.0: sequencing delay and survival by tumor genotype in stage IV colorectal cancer

- **Version:** 1.0, 2026-11-11. Final for registration, to be registered unchanged.
- **Author:** Christopher Uhl, PhD (Uhl Consulting LLC).
- **Registration:** the Open Science Framework (OSF) general registry, using the "Secondary Data Preregistration" template. This happens before any clinical or genomic data are downloaded. Link: <https://osf.io/eyq6b>.

**What I had seen before finalizing this plan:**
1. The public genieBPC R package documentation.
2. The CRC v2.0-public documentation, downloaded on 2026-11-04 (provenance in `docs/provenance_log.md`):
   - the Analytic Data Guide (Synapse syn39433168, version 3; file "GENIE BPC CRC v2.0-public Analytic Data Guide v5.pdf");
   - the variable synopsis (syn39433163, version 2).

   These describe variables and how they are coded. They contain no patient-level data and no results.
3. One published paper's aggregate results: Brown et al., *JAMA Oncology* 2022, described in section 1.
4. The Synapse listing of the release's files, on 2026-11-09: file names, sizes and checksums only. It shows no panel coverage file.

No clinical or genomic data files from this release have been downloaded. I have seen no patient-level rows, counts or outcomes from CRC v2.0-public.

**Abbreviations:**
- AACR Project GENIE: the American Association for Cancer Research's Genomics Evidence Neoplasia Information Exchange.
- BPC: the GENIE BioPharma Collaborative.
- CRC: colorectal cancer.
- NGS: next-generation (tumor) sequencing.
- OS: overall survival.
- HR: hazard ratio.
- KM: Kaplan–Meier.
- RMST: restricted mean survival time (average survival time up to a fixed horizon).
- IPTW: inverse probability of treatment weighting.
- MSI: microsatellite instability (MSI-H: high; MSI-L: low; MSS: stable).
- MMR: mismatch repair (dMMR: deficient; pMMR: proficient).
- TMB: tumor mutational burden.
- SMD: standardized mean difference.
- CI: confidence interval.
- OMOP: Observational Medical Outcomes Partnership, whose Common Data Model is used in section 4d.
- PRISSMM: the BPC curation model (pathology, radiology, imaging, signs, symptoms, tumor markers, medical oncologist assessments).
- SQL: Structured Query Language, used here to build the cohort in a database.

## 1. Background, and what this study adds
Patients enter a genomics cohort only once their tumor has been sequenced, often months or years after diagnosis. An analysis that starts the clock at diagnosis but ignores this delay counts time that patients had to survive in order to be included. That makes survival look better than it is.

**What is already known.** The BPC team showed this in this kind of data (Brown et al., *JAMA Oncology* 2022;8:287–291; the data guide cites it).
- In 659 patients with stage IV CRC, ignoring delayed entry overestimated median OS from diagnosis by 13.0 months.
- They also showed the same effect for OS measured from the start of first-line therapy.
- The fix is to let each patient enter the risk set only when they were sequenced (risk-set adjustment, also called left truncation).
- A KRAS wild-type subgroup appeared only for comparison with a published trial.

**What that paper did not do:**
- compare genotype groups with each other;
- report hazard ratios;
- test the assumption the correction depends on, that the timing of sequencing is unrelated to survival time. The authors named this as a limitation.

**This study:**
1. **Positive control:** reproduces the overall bias in stage IV CRC.
2. **Main question:** measures whether the bias differs by tumor genotype (RAS and BRAF V600E; MSI/MMR status in a secondary analysis), and how much it distorts the hazard ratios that compare those genotypes.
3. **Assumption check:** tests the independence assumption formally.
4. **Adjustment:** adds adjustment and standardization for center, age, sex, tumor location and year of diagnosis.

## 2. Questions
1. **Bias (primary).** By genotype group, how much does ignoring delayed entry change:
   - median OS and 3-year RMST;
   - the HRs for BRAF V600E vs RAS and BRAF V600E wild type, and for RAS-mutant vs wild type?
2. **Corrected estimates (primary).** What are OS and these HRs once delayed entry is handled, both unadjusted and adjusted?
3. **Assumption check.** Is the time from diagnosis to sequencing independent of survival time (quasi-independence)? How much do the corrected estimates move under a method that allows for dependence?

The aim is **descriptive and prognostic**, not causal: genotype is not an intervention, and no estimate here is a treatment effect.

## 3. Data source
- **Dataset:** AACR Project GENIE BPC, CRC v2.0-public (Synapse syn30991637). The data guide says the linked genomic data are GENIE 12.0-public. The clinical data were curated from medical records with the PRISSMM model, under the consortium's quality-assurance process (Lavery et al. 2022).
- **Files used:**
  - Clinical (syn39802567):
    - `patient_level_dataset.csv`
    - `cancer_level_dataset_index.csv`
    - `cancer_level_dataset_non_index.csv` (only to find other colorectal primaries)
    - `cancer_panel_test_level_dataset.csv`
    - `pathology_report_level_dataset.csv`
    - `regimen_cancer_level_dataset.csv`
  - Genomic (syn39802595): the mutation file, the gene-panel files and, if present, the panel coverage file.
  - The exact genomic file names are recorded at download. A different file name is not a deviation, as long as the content is the same.
- **Contributing centers in this release:** Dana-Farber Cancer Institute (DFCI), Memorial Sloan Kettering Cancer Center (MSK) and Vanderbilt-Ingram Cancer Center (VICC). University Health Network (UHN) is not part of CRC v2.0-public.
- **How patients were selected for BPC** (from the data guide):
  - OncoTree diagnosis of colorectal, colon, rectal, mucinous or signet-ring cell adenocarcinoma;
  - stage I–IV at diagnosis;
  - a sequencing report at a participating center between January 1, 2015 and April 30, 2018;
  - age 18 or older at sequencing;
  - "minimum of two years of follow-up after sequencing";
  - then random selection from the GENIE registry.

  I read the two-year rule as a requirement on *potential* follow-up, not a requirement to survive two years. Design check D2 tests this.
- **Deaths and last contact:**
  - Death comes from curated records, the electronic health record, the National Death Index, tumor registries or other sources (`hybrid_death_source`).
  - The censoring date is the guide's recommended composite last-known-alive date (`dob_lastalive_int`), which is built into the OS variables.
- **Privacy redaction.** For patients with `redacted` = "Yes", time intervals that indicate, or could identify, an age over 89 are withheld. Excluding these patients would mostly drop long survivors, which is outcome-dependent. So:
  - **Censored at age 89:** if `tt_os_dx_days` is withheld but `age_dx` is known, the patient is known to have been alive at age 89. They are censored alive at (89 − `age_dx`) × 365.25 days after diagnosis.
  - **Excluded:** patients whose `dx_cpt_rep_days` is withheld, because their entry time is unknown, and patients whose `age_dx` is withheld, because the age rule, the age-89 censoring and the age covariate all need it.
  - Both are counted.
- **Investigational drug names** are masked; their start dates are kept. This affects only the description of regimens in S2.
- **Terms:** the GENIE terms of access. Aggregate results only, no redistribution, and the consortium paper and release version are cited.

## 4. Study design
| Element | This study |
|---|---|
| Index cancer | A BPC Project cancer (`redcap_ca_index` = "Yes"). If a patient has more than one, the first (lowest `ca_seq`) |
| Stage | `stage_dx` = "Stage IV" (the guide's preferred derived stage) |
| Histology | `ca_hist_adeno_squamous` is not "Squamous cell", "Small cell carcinoma" or "Sarcoma". BPC eligibility already requires an adenocarcinoma subtype, so the broad registry category is checked only for clear mismatches, and a blank histology passes. The distribution is reported. SA7 restricts to "Adenocarcinoma" |
| Age | `age_dx` of 18 or older. BPC already requires 18 or older at sequencing, so this should exclude almost no one; the count is reported |
| Site | Appendix primaries (`ca_d_site` = C18.1, in whatever format the field uses) are excluded. BPC eligibility should already exclude them; the count is reported |
| NGS sample used | The **first** NGS report for the index cancer, among cancer-panel-test records whose `ca_seq` matches it. Deterministic order: smallest `dx_cpt_rep_days`, then the panel covering the most genes, then the lowest `cpt_number`. A report whose `dx_cpt_rep_days` is withheld is ranked after every report with a known time. Patients whose first report was chosen while another report's time was withheld are kept and counted. If every report's time is withheld, the patient is excluded under missing `dx_cpt_rep_days`. This SQL rule is authoritative. A genieBPC `select_unique_ngs()` build, whose final tie-break is random, is used only to cross-check the SQL build (D4). Tests linked to more than one cancer (`cpt_n_ca_seq` > 1) are kept and counted |
| Time zero | Diagnosis of the index cancer. For stage IV at diagnosis, this is also the start of metastatic disease |
| Delayed entry | Each patient enters the risk set at `dx_cpt_rep_days` (days from diagnosis to the first NGS report). A negative value enters at day 0 and is counted |
| Outcome | Death from any cause: `tt_os_dx_days` (days from diagnosis to death or last known alive) and `os_dx_status` (1 = dead, 0 = censored), with the age-89 rule in section 3 |
| Horizons | KM summaries to 5 years; RMST to 3 years. A year is 365.25 days and a month is 365.25 ÷ 12 days |
| Exclusions (each counted) | No NGS report for the index cancer; `dx_cpt_rep_days` missing or withheld, or `age_dx` withheld (section 3); missing `tt_os_dx_days` or `os_dx_status` not covered by the age-89 rule; first report returned on or after death (`cpt_report_post_death` = 1), on or after the last known alive date (`cpt_report_post_last_alive` = 1), or, for a patient censored at age 89, on or after that censoring time, since such patients enter after their follow-up ends; genotype not assignable (section 4a) |

### 4a. Genotype groups (primary)
Taken from the first NGS sample's mutation calls, linked by `cpt_genie_sample_id`. Calls are used as released, with no allele-fraction threshold.

**Qualifying variants:**
- Variant classes counted: `Missense_Mutation`, `In_Frame_Del` or `In_Frame_Ins`.
- The codon is read from the protein change, in the short form of the Human Genome Variation Society's protein notation (HGVSp; for example, p.V600E).
- An in-frame change spanning several codons qualifies if its range includes a listed codon.

**Groups**, assigned in this order so they cannot overlap:
1. **RAS-mutant:** a qualifying KRAS or NRAS variant at codon 12, 13, 59, 61, 117 or 146.
2. **BRAF V600E:** protein change p.V600E, in a tumor not already classed as RAS-mutant.
3. **RAS and BRAF V600E wild type:** every other tumor whose panel covers KRAS, NRAS and BRAF. This follows common clinical-trial usage, so BRAF variants other than V600E stay in this group. SA4 tests that choice.

**Not assigned (excluded, counted):** tumors whose panel does not cover every listed codon (KRAS and NRAS codons 12, 13, 59, 61, 117 and 146, and BRAF codon 600), whatever their calls show. So every group, wild type included, needs a panel that covers KRAS, NRAS and BRAF. A qualifying variant found on such a panel is not used, so whether a tumor is assigned depends on its panel, not on its result.
- **Coverage check:** at codon level from the panel coverage file if the genomic files include one, otherwise at gene level from the gene-panel files. Which file was used is recorded.

**Co-mutants:** a tumor with both a qualifying RAS variant and BRAF V600E is RAS-mutant under the order above. The count is reported, and SA3 excludes these tumors.

### 4b. MSI/MMR groups (secondary analysis S1)
Taken from the pathology dataset, which records every report from the month of the first BPC Project diagnosis onward.
- **Results that count:**
  - MSI comes from `msi_result`, `msi_result_2` and `msi_result_3` (these record MSI testing by polymerase chain reaction).
  - MMR comes from `mmr_result`, `mmr_result_2` and `mmr_result_3`, the overall interpretation of protein staining.
  - Only reports with at least one specimen whose `path_ca_type1`–`path_ca_type45` is "Colon Cancer", "Colon/Rectum Cancer" or "Rectum and Rectosigmoid Cancer" are used.
- **Timing rule:** primary S1 uses only tests reported on or before the first NGS report. That means the result's own report date (`msi_prepaint`, `msi_prepaint_2` or `msi_prepaint_3` for the first, second or third MSI result, and likewise for MMR; days from birth to the test report) is no later than `dob_cpt_report_days`. A result whose date is withheld or missing is not known to come before the first NGS report, so only SA9 uses it. Using later tests would make "known status" depend on surviving long enough to be tested. SA9 uses all tests.
- **Excluded from S1 (counted):**
  - patients with more than one BPC Project cancer;
  - patients with any colorectal cancer in the non-BPC Project cancer dataset. Those patients' colorectal pathology reports may belong to another primary.
- **MSI-H/dMMR:** any qualifying result of "MSI-H: HIGH" or deficient mismatch repair.
- **MSS/pMMR:** at least one MSS, MSI-L or proficient result, and no MSI-H or deficient result.
- **Unknown:** no qualifying test, or indeterminate results only. This group is described, not compared.
- **Discordant** (both kinds of result): classed MSI-H/dMMR and counted. SA8 excludes them.
- **Fallback:** if more than 30% of S1-eligible patients are Unknown, S1 instead compares TMB of 20 or more mutations per megabase (a million DNA bases) on the first panel with TMB below 20, labeled as a hypermutation proxy.
  - TMB is the number of non-synonymous coding mutations on the first sample (variant classes `Missense_Mutation`, `Nonsense_Mutation`, `Frame_Shift_Del`, `Frame_Shift_Ins`, `In_Frame_Del`, `In_Frame_Ins`, `Splice_Site`, `Nonstop_Mutation` and `Translation_Start_Site`), divided by the panel's coding size in megabases.
  - If the genomic files do not give panel sizes, S1 is descriptive only.
  - Under the fallback, SA8 and SA9 are not run, since both concern MSI/MMR results.

### 4c. Covariates
- **Age at diagnosis:** `age_dx`, as a restricted cubic spline with 3 knots, at the 10th, 50th and 90th percentiles of age among the patients in the model (the default in Harrell's rms package). Each adjusted model sets its own knots, so S1's model uses S1's patients.
- **Sex:** `naaccr_sex_code`, Male or Female. Other categories, expected to be very rare, are treated as missing for modeling.
- **Center:** `institution` (DFCI, MSK, VICC). Reference: MSK.
- **Tumor location:** `crc_type` (Left colon, Right colon, Rectal, Other), the curated BPC variable.
- **Year of diagnosis:** the release has no direct variable. It is approximated as floor(`birth_year` + 0.5 + `dob_ca_dx_days` / 365.25), accurate to about one year; the 0.5 assumes a mid-year birth date. If `birth_year` is withheld, the year is approximated from the first NGS report instead, as floor(`cpt_seq_date` + 0.5 − `dx_cpt_rep_days` / 365.25), where `cpt_seq_date` is the year of sequencing. If that is withheld too, the year is missing (section 9). The number of patients dated each way is reported.
  - Bands: 2012 or earlier; 2013–2015; 2016–2018.
  - A band with fewer than 30 patients is merged before modeling, judged on counts only. An end band merges into 2013–2015. Then, if 2013–2015, with whatever joined it, still has fewer than 30, it merges with the smaller of its remaining neighbors (the earlier one if they tie). If only one band would be left, the analysis stops, and what is done instead is logged as a deviation.
  - The bands are merged once, from the patients in the primary pass 3a model, and every adjusted model (S1, SA2, SA8 and SA9 included) and S3 use the merged bands.
- **Race and ethnicity:** `race_ethnicity`, reported descriptively only.
- **Diagnosis-to-report delay:** `dx_cpt_rep_mos`, reported descriptively.
- **Specimen type:** the first NGS sample's `sample_type`, reported descriptively.

### 4d. Data model (OMOP-lite in DuckDB)
The analytic cohort is mapped to these OMOP Common Data Model v5.4 tables. Every cohort rule above is versioned SQL in `sql/`:
- `person`
- `observation_period`: starts at the first NGS report (study entry), not at diagnosis, so the data model itself does not create immortal time
- `condition_occurrence` (index CRC diagnosis and stage)
- `measurement` (genotype from NGS; MSI/MMR from pathology)
- `drug_exposure` (regimens)
- `death`

BPC gives intervals, not dates, so each patient's diagnosis is placed on July 1 of the estimated year of diagnosis (section 4c), and every other date is that date plus its interval, rounded down to a whole day. A withheld year of birth is estimated from that year and the age at diagnosis. Intervals stay exact; calendar dates are approximate, and the analysis uses only intervals. Each value is coded with a standard OMOP concept checked on Athena and listed in `sql/omop_concepts.yml`. A value with no standard concept is coded 0 and keeps its text, and every such value is counted. An MSI/MMR result with no date, or a regimen whose start is withheld, can't be dated and is left out of these tables and counted. The tables hold row-level data and stay in the local data folder. The analysis cohort is then rebuilt from these tables alone, by a cohort definition in SQL, and must agree with the SQL build patient for patient: the same patients, genotype group, entry, exit and outcome, and for S2 the same first-line start, with the SQL build's days rounded down as the dates were. Passes 1 and 2 are also run on both, and the estimates compared. This rebuild checks the data model and runs after the primary analysis: a disagreement is reported and investigated, and doesn't change the results, which come from the SQL build. OMOP keeps no regimen number, so there S2's first line is the earliest drug exposure on or after diagnosis; where that differs from the SQL build's, the SQL build is used and the difference reported.

The naive analysis deliberately ignores the observation-period start. The SQL build and the genieBPC build must agree, as D4's first check says, before any analysis.

## 5. Design checks before the primary analysis
- **D1. Feasibility gate (patient counts only):** each primary genotype group needs at least 30 eligible patients.
  - If BRAF V600E falls short, it is reported descriptively: it stays in every model, so the other comparison is unchanged, but its own estimates and its comparison with wild type are described, not labeled. It is not merged with other BRAF variants.
  - If the MSI-H/dMMR group falls short, S1 is descriptive only.
  - If the MSS/pMMR group falls short, S1 is likewise descriptive only.
  - If RAS-mutant or wild type falls short, the primary analysis can't run as planned: it stops, and what is done instead is logged as a deviation before any outcome is analyzed.
- **D2. The two-year follow-up rule:** the number of eligible patients who died less than 730 days after their first NGS report.
  - If this is below 11 (reported as "<11"), BPC selection in effect required surviving two years after sequencing.
  - Every analysis then enters patients at report + 730 days, logged as a pre-planned change.
  - A patient whose follow-up ends on or before their report + 730 days then has no time at risk. They are excluded from every pass, including the naive one, and counted, and D1 is applied to the patients who remain.
- **D3. Flow diagram:** counts excluded at each step.
  - The steps follow the order of the section 4 table, and each patient is counted at the first rule they fail. The order changes the count at each step, not the final cohort.
  - Counts below 11 are suppressed. So that a hidden count can't be worked out by subtracting the counts shown before and after it, a step that excludes 1–10 patients is merged with the next step (a small last step with the one before) until every count shown is 0 or at least 11. If no merging makes the diagram safe, it is not published.
  - The exact counts stay in the local data folder.
- **D4. Cohort audit (always run, before any outcome is analyzed):**
  - the SQL and genieBPC builds give the same count and the same patients after the stage and histology steps, the last steps of the flow diagram (D3) that genieBPC can apply, and pick the same first NGS report for each of them. A patient whose first report genieBPC can't pick as this plan does (two reports on the same first day, a withheld report time, or a random pick), or whom genieBPC can't build as this plan does (a blank histology, which genieBPC can't keep, or cancers listed out of `ca_seq` order, since genieBPC goes by the order of the file), is counted and not compared;
  - entry is earlier than exit for every patient;
  - the R and Python builds of the analysis cohort (the same SQL rules, run once from each language) agree, patient by patient: the same patients, with the same genotype group, entry, exit and outcome, and the same covariates for the adjusted models. Agreement of the pass 1 and 2 estimates is the reconciliation log in section 6, which comes after outcomes are analyzed.

  The audit result is reported whatever the later results show. If any check fails, no outcome is analyzed until the cause is found. A coding error is fixed and D4 is rerun. A difference that comes from genieBPC itself is counted and described, and the SQL build is used.

## 6. Primary analysis
**Passes**, all in the same eligible cohort:
1. **Naive, unadjusted:** KM and Cox models from diagnosis, ignoring delayed entry. This is the common error.
2. **Corrected, unadjusted:** KM and Cox models in counting-process form, `Surv(entry, time, event)`, with entry = `dx_cpt_rep_days`.
3. **Adjusted**, in matched naive and corrected versions, so the adjustment is the same on both sides:
   - **3a. Covariate-adjusted Cox models** (age spline, sex, center, tumor location, year band), fitted naive and corrected. The corrected adjusted HRs are the **primary adjusted HRs**. They are valid if entry and survival are independent given the covariates.
   - **3b. IPTW-standardized survival curves**, weighted naive and weighted corrected, with weighted Cox models, naive and corrected, for the HRs.
     - The weights are stabilized and come from a multinomial propensity model for the three-level genotype (same covariates), fitted with WeightIt. WeightIt's "ATE" option (named for the average treatment effect) here means standardized to the covariate mix of the analyzed (sequenced) cohort. It is not a causal effect.
     - The weights are trimmed at the 1st and 99th percentiles, and balance is reported with cobalt (target: absolute SMDs below 0.1). Balance is checked on every term of the propensity model, as the largest absolute SMD across the pairs of genotype groups, with binary terms standardized too.
     - Balance is reported whatever it shows, and the model is not re-specified. If any SMD stays at 0.1 or above, 3a remains the main adjusted result and the 3b curves are labeled as imperfectly balanced.

Every Cox model handles tied death times by Efron's method.

**Main estimates:**
- **Primary bias, by genotype group:** pass 1 minus pass 2 (both unadjusted), for median OS (months) and 3-year RMST.
- **Primary bias in the comparisons:** for BRAF V600E vs wild type and RAS-mutant vs wild type:
  - the ratio of HRs from pass 1 and pass 2;
  - the change in the between-group difference in 3-year RMST (the pass 1 difference minus the pass 2 difference).
- **Adjusted bias:** the same contrasts within pass 3a (HRs) and within 3b (medians and RMST).
- **Corrected results:** medians and 3-year RMST from passes 2 and 3b, and HRs from passes 2, 3a and 3b.
- **Median rule:** the median is the earliest time at which the KM curve is at or below 0.5. If the curve equals 0.5 exactly over a stretch of time, the midpoint of that stretch is used. This is the R survival package's convention. The Python re-derivation applies the same rule, so a difference in convention can't appear as a discrepancy between the two.
- If a group's naive or corrected median is not reached within 5 years, its median difference can't be computed, and RMST is that group's summary. A median, or a limit of its CI, that comes after 5 years is reported as not reached.

**Positive control:** the whole-cohort, unadjusted naive-minus-corrected median OS (pass 1 − pass 2), reported beside Brown et al.'s 13.0 months.
- Their cohort was profiled in 2015–2017 from an earlier release, so some difference is expected.
- The comparison is descriptive. No definition in this plan is changed to move it; D4 runs regardless.

**Confidence intervals:** 95%.
- Cox HRs: robust standard errors.
- Unweighted KM medians: the log-log method.
- Weighted KM medians, every RMST, and every naive-minus-corrected difference or HR ratio: percentile intervals from a patient-level bootstrap with 1,000 resamples. Weights are refitted in each resample. The covariate coding (the knot ages and the merged year bands) is set once, from the patients in the model, and kept in every resample; the models are refitted in each. If any resample can't give a value for an estimate, such as a median not reached within 5 years, that estimate's interval isn't computed and the number of such resamples is reported. Its label then rests on the point estimate alone, so it can be material but not clearly material. t*(g), and which groups' conditional contrasts are co-primary, are set once from the analysis cohort and kept in every resample.

**Stability rule for left-truncated curves.** A left-truncated KM curve is unstable when few patients have entered: one early death among two or three at risk moves the whole curve.
- The rule applies to the primary analysis.
- For each group g, t*(g) is the earliest entry day after which at least 20 of its patients are in the corrected risk set (entered and still followed). Patients who enter on a day are at risk only after it, so a death on t*(g) itself has fewer than 20 patients at risk and counts as before t*(g).
- If any death in group g comes at or before t*(g), the conditional contrast becomes **co-primary** for that group. That contrast compares naive and corrected survival, both conditional on surviving to t*(g). It uses the same summaries as the primary bias: the median and the 3-year RMST of each conditional curve, measured from diagnosis, naive minus corrected, with the same bars and labels (section 11).
- If group g's corrected risk set never reaches 20 patients, its corrected curve is unstable throughout and it has no t*(g). Its own bias estimates (passes 1 and 2, and 3b) are then described, not labeled, and the reason is stated.
- Separately, the privacy rule suppresses any risk-table count below 11.

**Software:**
- R: survival, genieBPC 2.2.0, WeightIt, cobalt, tranSurv, mice, with versions locked in `renv.lock`.
- A separate re-derivation of passes 1 and 2 in Python with lifelines, using its delayed-entry support. It re-derives the KM estimates, the hazard ratios and their model-based standard errors. lifelines can't compute robust standard errors with delayed entry, so those come from R alone, and the log says so. Differences go in a reconciliation log.

## 7. Secondary analyses
- **S1.** Passes 1, 2 and 3a for MSI-H/dMMR vs MSS/pMMR (section 4b).
- **S2 (exploratory). OS from the start of first-line systemic therapy.**
  - First line: the earliest regimen for the index cancer (ordered by `regimen_number_within_cancer`) that starts at or after diagnosis (`dx_reg_start_int` of 0 or more). Earlier-starting regimens are skipped.
  - Outcome: `tt_os_g_days` and `os_g_status`.
  - Entry: the later of regimen start and the first NGS report (`dx_cpt_rep_days` − `dx_reg_start_int`, or 0 if that is negative).
  - Analysis: passes 1 and 2 for the same three genotype groups.
  - Patients with no qualifying regimen are excluded and counted.
  - A regimen whose start is withheld is skipped, like an earlier-starting one. A patient censored at age 89 is censored at the same time as in the primary analysis, counted from the regimen start. If D2 moves entry to report + 730 days, S2's entry moves with it.
- **S3 (descriptive).** The distribution of diagnosis-to-report delay by genotype group, center and year band. This shows how the bias arises.

## 8. Sensitivity analyses and bias checks
SA1, SA3, SA4 and SA7 rerun passes 1 and 2 and the primary bias estimates, with their intervals and labels; SA8 and SA9 rerun S1 (passes 1, 2 and 3a); SA2 reruns pass 3a. S2 and each of these apply D1 to their own patients: a comparison with a group below 30 is described, not labeled. In SA1, "within 6 months" means a report at most 182.6 days (6 × 365.25 ÷ 12) after diagnosis, a report before diagnosis included; SA7 leaves out a blank histology. S3's year bands are the merged bands of pass 3a.

- **SA1.** Restrict to patients whose first NGS report came within 6 months of diagnosis. Naive and corrected estimates should converge.
- **SA2.** Re-fit pass 3a with the Cox model stratified by center instead of adjusted for it.
- **SA3.** Exclude tumors with both a qualifying RAS variant and BRAF V600E.
- **SA4.** Remove from the wild-type group any tumor with another qualifying BRAF variant in exon 11 or exon 15, where non-V600 BRAF variants that change signaling cluster. The exon is read from the codons the protein change spans, on transcript NM_004333: exon 11 is codons 439–478 and exon 15 is codons 581–620, a codon split across an exon edge counting as in. A qualifying variant is one of section 4a's variant classes on the first sample, with any protein change other than p.V600E.
- **SA5. Proportional hazards check:** the global Schoenfeld test on the pass-2 Cox model. The test is survival's `cox.zph`, on its default Kaplan–Meier time scale. The split HRs cut each patient's follow-up at 365.25 days and give each group its own HR in each period, from the same corrected model, with robust standard errors.
  - HRs and RMST differences are always both reported.
  - If p < 0.01, HRs split at 12 months are added, and RMST differences become the main comparison summary.
- **SA6. Quasi-independence check.** The conditional Kendall's tau between entry time and survival time (Martin and Betensky 2005; `tranSurv::cKendall`, method "MB").
  - It is reported with its 95% CI for the whole cohort and every genotype group.
  - For every group, survival is also re-estimated with the transformation-model estimator for dependent truncation (`tranSurv::trSurvfit`). That estimator gives survival curves and medians only, without HRs or weights. It is used with tranSurv's default linear transformation, and its medians follow the median rule and the 5-year limit above (section 6). A difference between its curve and the KM curve is reported, not read by itself as evidence of dependence: only the tau CI flags a group.
  - A group whose tau CI excludes 0 is flagged beside its corrected estimates.
  - Dependence could come from clinical worsening prompting sequencing, or from calendar-time windows on sequencing.
- **SA7.** Restrict to `ca_hist_adeno_squamous` = "Adenocarcinoma".
- **SA8.** S1 with discordant MSI/MMR patients excluded.
- **SA9.** S1 using all qualifying MSI/MMR tests, whatever their date.

## 9. Missing data
- **Complete-case rule:** complete-case analysis is used if 5% or fewer of eligible patients have any missing covariate in the adjustment set.
- **Imputation:** if more, multiple imputation for covariates only.
  - 20 imputations with mice.
  - The imputation model includes the event indicator, the Nelson–Aalen cumulative hazard (computed with delayed entry) and the entry time.
  - HRs are pooled by Rubin's rules.
  - For bootstrap-based quantities, each bootstrap resample is imputed once, and percentile intervals are taken across resamples. Their point estimates are the averages across the 20 imputations.
- **Genotype or the delay interval missing:** the patient is excluded and counted.

## 10. Multiple testing
No formal correction for multiple testing is made, for three reasons:
- No conclusion rests on a test of whether an effect is zero. Whether bias is material is decided by the point estimate against the bars in section 11. A correction would not change that decision; it would only widen the intervals.
- The contrasts answer separate questions, and no conclusion depends on any one of them reaching a label (Bender and Lange 2001). Two are primary, BRAF V600E vs wild type and RAS-mutant vs wild type (section 6), and one is secondary, MSI-H/dMMR vs MSS/pMMR (S1).
- The estimates share patients and are strongly correlated, so a Bonferroni-type correction (one that divides the 5% error rate by the number of estimates) would be overly strict.

How to read the results:
- Each label in section 11 applies to its own estimate. Many estimates are labeled, and the sensitivity analyses rerun them, so one may reach "clearly material" by chance. Every labeled estimate is reported whatever its label, within the privacy rules (section 13).
- SA6 checks four intervals, one for the whole cohort and one for each genotype group, so a group may be flagged by chance. Section 12 says how a flag is read; a flag changes no estimate or label.
- S2, S3 and every sensitivity analysis are labeled supportive or exploratory.

## 11. Decision rules (set before the data are seen)
- **Feasibility:** D1 and D2 (section 5).
- **Material bias.** Each bar applies in either direction.
  - **In a group's survival:** a naive-minus-corrected difference of 3 months or more in median OS, or of 2 months or more in 3-year RMST. The RMST bar is lower because RMST is capped at 36 months, so it moves less than the median.
  - **In a comparison between groups:** |HR(naive) / HR(corrected) − 1| of 0.10 or more, or a change of 2 months or more in the between-group difference in 3-year RMST (section 6).
- **Estimate and interval.** The point estimate decides whether bias is material. The 95% CI is reported beside every estimate, and each result gets one of three labels:
  - **clearly material:** the point estimate and the whole 95% CI are at or beyond the bar, on the same side;
  - **material:** the point estimate is at or beyond the bar, but the CI crosses it;
  - **not material:** the point estimate falls short of the bar.
- **A group or comparison as a whole** shows material bias in a pass if any of its estimates in that pass is labeled material or clearly material. After a proportional-hazards violation (SA5), a comparison's judgment rests on its RMST label; its HR-ratio label is still reported.
- **Stability:** the t*(g) rule (section 6).

## 12. What would change the conclusions
- **A short typical delay** (median under 2 months) in a group: little bias is expected there. That is still a valid finding, and it would be reported as such.
- **A proportional-hazards violation** (SA5): RMST summaries take over from single HRs, and a comparison's judgment of material bias rests on its RMST label (section 11).
- **Dependence between entry and survival** (SA6): that group's corrected estimates are flagged. The transformation-model curves are given equal weight, and the direction of the difference is discussed.
- **A failed D2 check:** results describe patients who survived two years past sequencing. That narrower population is stated in every summary.
- **Unstable early risk sets:** the conditional contrast becomes co-primary for that group, or, if the group's risk set never reaches 20, its bias estimates are described, not labeled (section 6).

## 13. Reporting and privacy
- Aggregate results only. Counts below 11 are suppressed: risk tables, group counts, the D2 count and any statistic computed from fewer than 11 people. This includes a count that could be worked out by subtracting published counts, within one table or across tables (for example, S1's total beside the eligible cohort's). Such a count is protected the same way as in D3: the counts involved are merged, or one of them is not published. A secondary or sensitivity analysis's group count is published only if it differs from the primary analysis's (or S1's) by 0 or at least 11 patients. Curves and risk tables are published for the primary analysis only.
- KM curves show only aggregate step functions, with risk tables at fixed times. A curve is drawn only over the times at which at least 11 patients are at risk, as its steps, without censoring marks. A survival estimate at a fixed time is reported only if at least 11 patients are at risk then. A median, RMST or HR is reported if its group has at least 11 patients. In the risk tables, a naive number at risk minus the corrected one counts the patients alive whose report isn't back yet; where that is 1–10, the naive number is not published. A total is not published beside a hidden group.
- The registered plan, code, and aggregate tables and figures are public. Row-level data never leave the local data folder.
- No code from the published paper is used; its methods are followed as published.

## References
- AACR Project GENIE Consortium. *Cancer Discovery* 2017;7:818–831.
- Bender R, Lange S. Adjusting for multiple testing—when and how? *Journal of Clinical Epidemiology* 2001;54(4):343–349.
- Brown S, Lavery JA, Shen R, et al. Implications of selection bias due to delayed study entry in clinical genomic studies. *JAMA Oncology* 2022;8(2):287–291.
- Lavery JA, Lepisto EM, Brown S, et al. A scalable quality assurance process for curating oncology electronic health records: the Project GENIE Biopharma Collaborative approach. *JCO Clinical Cancer Informatics* 2022;6:e2100105.
- Martin EC, Betensky RA. Testing quasi-independence of failure and truncation times via conditional Kendall's tau. *Journal of the American Statistical Association* 2005;100:484–492.

## Deviations log (fill in after registration; never edit the registered version)
| Date | Section | What changed | Why | Effect on results |
|---|---|---|---|---|
| 2026-11-12 | 13 | The Kaplan–Meier curves of BRAF V600E and of all patients are not published. The figure keeps BRAF V600E's panel and numbers at risk, with a note where its curves would be. | Each step of a curve gives away its number at risk. These curves would have given away numbers at risk that the risk table hides, and a count of 1 to 10 patients alive whose report wasn't back yet. Section 13's rule on counts worked out from published numbers ("one of them is not published"). | None. No estimate or label changes. |
| 2026-11-12 | 13 | Survival estimates at fixed times are not published for groups whose size `counts.csv` hides: S2's wild type and BRAF V600E, SA4's wild type, and SA7's wild type and BRAF V600E. | With nobody censored before it, a survival estimate is the survivors divided by the group's size; two of them gave a hidden size away exactly. Same rule. | None. These groups' medians, RMST, contrasts and labels are published. |
| 2026-11-12 | 8 (SA6) | Two checks not in the plan, run after the outputs were written: Kendall's tau by tranSurv's two censoring-weighted estimators (IPW1, IPW2) beside the plan's MB, and a trace of how the transformation model picks its setting. | SA6's transformation-model medians differed sharply from the Kaplan–Meier medians. | None on any estimate or label; SA6 still flags no group. The estimators disagree in sign, and the model's medians depend on which of several settings it picks, so SA6 is reported as inconclusive. |
