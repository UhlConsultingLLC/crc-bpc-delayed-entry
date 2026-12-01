# How much does sequencing delay bias survival estimates by tumor genotype in stage IV colorectal cancer?

*An independent analysis of the AACR Project GENIE BioPharma Collaborative colorectal cancer cohort (CRC v2.0-public), using published methods.*

## The question
Patients enter a genomics dataset only once their tumor has been sequenced, often months after diagnosis. A survival analysis that starts the clock at diagnosis but ignores that delay counts time patients had to survive just to be included. That makes survival look better than it is, and the size of the error can differ between genotype groups. The GENIE BPC team has shown this bias for stage IV colorectal cancer as a whole (Brown et al., *JAMA Oncology* 2022). This project asks whether it differs by tumor genotype. It measures how much the delay changes survival estimates and hazard ratios by RAS, BRAF V600E and mismatch-repair (MSI) status, tests the independence assumption the standard correction relies on, and shows the corrected analysis.

## Data
| Dataset | Version / release | Access | Terms | How it's used here |
|---|---|---|---|---|
| AACR Project GENIE BPC, colorectal cancer | CRC v2.0-public (Synapse syn30991637) | Managed access through Synapse | GENIE terms of access; aggregate results only; cite the consortium and release | Diagnosis, sequencing-report, regimen and survival tables; tumor mutations |

Row-level data are **never** stored in this repository. See [DATA_POLICY.md](DATA_POLICY.md) and [docs/provenance_log.md](docs/provenance_log.md).

## Analysis plan
Final plan: [analysis_plan/SAP_v1.0.md](analysis_plan/SAP_v1.0.md), written after reading only the data documentation. It was registered on the Open Science Framework (OSF) on 2026-11-11, before the clinical and genomic data were downloaded: <https://osf.io/eyq6b>.

## Results
**Full results:** the results note reports every registered analysis, with the deviations and the limits: <https://doi.org/10.5281/zenodo.24726916>. The study page gives the main results with figures: <https://uhlconsultingllc.com/research/colorectal-sequencing-delay/>.

Aggregate results only; counts below 11 are suppressed. Every number comes from the study's privacy-checked output tables, which are kept out of this repository (see [outputs/README.md](outputs/README.md)). The deviations log at the end of the plan lists what is published differently from the plan.

**Who is in the analysis.** 1,485 patients are in the release. 701 had stage IV disease at diagnosis. 45 of those were left out because their first sequencing report came back after their follow-up ended, which leaves 656:
- 291 wild type;
- 327 RAS-mutant;
- 38 BRAF V600E.

The median wait from diagnosis to the first report was 6.3 months (quartiles 2.4 to 19.5). For patients diagnosed in 2012 or earlier, it was 56.5 months.

**Main finding: counting survival from diagnosis overstates it in every genotype group.**
- **Counted from diagnosis:** half the patients were alive at 38.1 months.
- **Counted from each patient's first report** (delayed entry): half had died by 25.7 months.

The 12.5-month difference (95% CI 9.1 to 16.3) is the study's positive control. It agrees with the 13.0 months Brown et al. reported in 659 patients.

Over the first 3 years, the overstatement in average months alive (3-year RMST) was:

| Group | From diagnosis | From first report | Overstated by (95% CI) | Label |
|---|---|---|---|---|
| Wild type | 30.9 | 28.0 | 2.9 (2.2 to 3.7) | clearly material |
| RAS-mutant | 27.1 | 21.4 | 5.6 (3.7 to 8.6) | clearly material |
| BRAF V600E | 23.2 | 18.4 | 4.8 (2.5 to 7.9) | clearly material |

The plan's bar for a material overstatement in 3-year RMST is 2 months. "Clearly material" means the whole interval is past the bar.

**How the bias changes the genotype comparisons.** The naive clock flatters some groups more than others, so it also changes how the groups compare. It does that differently on the two scales.

| Comparison | From diagnosis | From first report | Bias (95% CI) | Label |
|---|---|---|---|---|
| RAS-mutant vs wild type: gap in 3-year RMST | −3.8 months | −6.5 months | understated by 2.7 (0.6 to 5.8) | material |
| BRAF V600E vs wild type: gap in 3-year RMST | −7.7 months | −9.6 months | understated by 1.9 (−0.4 to 5.2) | not material |
| RAS-mutant vs wild type: hazard ratio | 1.67 | 1.60 | ratio 1.04 (0.93 to 1.17) | not material |
| BRAF V600E vs wild type: hazard ratio | 2.64 | 2.30 | ratio 1.15 (0.93 to 1.39) | material |

The bars for a comparison are 2 months for the change in the RMST gap, and 0.10 (a 10% change) for the ratio of the two hazard ratios.

- **In months**, the naive clock makes RAS-mutant patients look 2.7 months closer to wild type than they are. It adds 5.6 months to them but only 2.9 to wild type.
  - With weighted curves (pass 3b), the understatement is 3.4 months (1.1 to 6.6).
  - Pass 3b's weighting left some covariates imbalanced, so pass 3a is the main adjusted result.
- **In relative terms**, the naive clock overstates BRAF V600E's hazard ratio by 15%, but the interval includes no change.
  - After adjusting for age, sex, center, tumor location and year of diagnosis (pass 3a), the ratios are 0.98 (0.90 to 1.06) for RAS-mutant and 1.06 (0.92 to 1.27) for BRAF V600E. Neither is material.
- **Under the plan's rule**, both comparisons show material bias: RAS-mutant through its RMST gap, BRAF V600E through its hazard ratio.
- **The direction never flips.** Both genotypes do worse than wild type on either clock. The primary adjusted hazard ratios (from first report, pass 3a) are 1.68 (1.35 to 2.08) for RAS-mutant and 1.91 (1.13 to 3.21) for BRAF V600E.

**Checks.** The plan's secondary and sensitivity analyses all support the main finding.
- **Short waits (SA1).** These are the patients whose first report came back within 6 months of diagnosis: 135 wild type, 165 RAS-mutant, 20 BRAF V600E.
  - If the bias comes from the wait, it should almost vanish here, and it does: no overstatement reaches its bar. The largest is RAS-mutant's 3-year RMST, at 1.97 months, just under the 2-month bar.
  - These patients' median survival from first report was 26.5 months. That is close to the full cohort's corrected 25.7 months and far from its naive 38.1.
- **The clock started at first-line treatment (S2).** The bias remains in every group: 3-year RMST is still overstated by 3.0 months in wild type, 4.4 in RAS-mutant and 4.3 in BRAF V600E.
- **Other choices (SA2, SA3, SA4, SA7).** These are:
  - stratifying the adjusted model by center;
  - excluding tumors with both a RAS variant and BRAF V600E (there were none);
  - removing other BRAF variants from the wild-type group;
  - keeping adenocarcinomas only.

  None of these changes the pattern. Every group is still overstated, RAS-mutant the most, and RAS-mutant's gap with wild type is still understated, by 2.7 to 2.8 months.
- **One hazard ratio per comparison (SA5).** The Schoenfeld test gives p = 0.12, against the plan's bar of 0.01, so a single hazard ratio fairly summarizes each comparison.
- **The uncertain start of the corrected curves (stability rule).**
  - **When it applies:** early on, few patients have their report back. So the corrected curve can rest on fewer than 20 patients, and one death moves it a lot.
  - **Which groups:** RAS-mutant and BRAF V600E each had a death in that stretch. For them, curves restarted where 20 patients had entered are co-primary. Wild type had no death in that stretch.
  - **RAS-mutant:** its overstatement stays clearly material, at 4.4 months of 3-year RMST (3.3 to 5.7).
  - **BRAF V600E:** its overstatement shrinks to 1.8 months (0.6 to 3.4), which is not material. Its median overstatement, though, rises to 4.2 months (material; no interval could be computed). See the limits.

**Limits.**
- **The key assumption is untested in practice (SA6).** Delayed entry corrects for the wait only if, among patients still alive, the timing of the report says nothing more about survival.
  - The plan's test (conditional Kendall's tau, MB method) finds no such link in any group. For all patients, tau is −0.045 (95% CI −0.104 to 0.014).
  - Two post hoc checks, listed in the deviations log, weaken that reassurance. tranSurv's censoring-weighted estimators of the same tau disagree in sign, and both intervals exclude 0: IPW1 gives −0.070 and IPW2 gives +0.121.
  - The transformation model's medians depend on which of several settings it picks, so they aren't quoted here.
  - Both the wait and the end of follow-up depend on the year of diagnosis, which may be why the estimators disagree.
- **Different eras feed different parts of the curves.** Patients diagnosed in 2012 or earlier entered about 5 years after diagnosis, so the early part of every corrected curve rests on patients diagnosed later, under newer treatment.
- **BRAF V600E is small (38 patients), and its result is fragile.**
  - Its RMST overstatement is clearly material in the primary analysis, but not once the uncertain start is set aside. There, its median overstatement becomes material instead. Each time, only one measure crosses its bar.
  - The bias in its hazard ratio (1.15) has an interval that includes no change, and it drops to 1.06 after adjustment.
  - Read the BRAF V600E results for their direction, not their size.
- **MSI/MMR status (S1) is described only.** 42% of S1 patients had no MSI or MMR result reported by their first sequencing report, and the release gives no panel sizes for the plan's fallback (tumor mutational burden). Only 12 patients are MSI-H/dMMR.
- **The weighted curves (pass 3b) are imperfectly balanced.** After weighting, 10 of 13 covariate terms still differ between some pair of groups by a standardized mean difference of 0.1 or more, and two by more than 0.2. Pass 3a is the main adjusted result.
- **Many estimates are labeled, with no correction for multiple testing** (plan section 10). A single label can land by chance; the pattern across analyses carries more weight.
- **Some outputs are left out for privacy.**
  - Counts below 11 are hidden, and so are counts that could be worked out from published numbers.
  - The curves of BRAF V600E and of all patients are not published, and neither are the survival estimates of groups whose size is hidden. Both would give such counts away (see the deviations log).
  - The balance table gives its before-weighting differences to two decimals, because three would let the genotype-by-center and genotype-by-year counts be worked out.

## Post hoc additions (exploratory)
These are not in the registered plan. They were added after the results above were read, so treat them as exploratory. They are computed from the study's output tables, or tested on made-up data only, and they change no reported estimate, label or count, so the deviations log is unchanged. The details are in [docs/provenance_log.md](docs/provenance_log.md), under "Post hoc additions (exploratory)".

- **Where the overall overstatement comes from.** Counting from diagnosis adds 4.86 months to all patients' 3-year RMST. Split as each group's share of patients times its own months added, that is 1.29 months for wild type, 2.80 for RAS-mutant (58% of the total) and 0.28 for BRAF V600E. The other 0.49 months is left over: patients enter at different times, so the all-patient curve counted from first report isn't an average of the group curves. The median overstatement (12.5 months) can't be split this way.
- **Correcting other cohorts.** Two tools in `python/src/crcbpc/reanalyze.py`, tested on made-up data only:
  - `compare_clocks` reruns any cohort that records each patient's diagnosis, first report and last follow-up dates on both clocks, with the estimators of passes 1 and 2.
  - `expected_overstatement` gives a rough estimate for a cohort that has only results counted from diagnosis, from its genotype mix: about 2.9 months of 3-year RMST for a wild-type cohort, 5.6 for a RAS-mutant one and 4.3 for half and half. It applies only to cohorts like this one, diagnosed by 2018 and sequenced months to years later. Where the report comes soon after diagnosis the overstatement nearly disappears (SA1), so for such cohorts it over-corrects.

## How to reproduce
See the template steps: download the data yourself under the GENIE terms, set `config/paths.yml`, then run the scripts in `scripts/README.md`. Tests run on synthetic fixtures only.

## License and citation
Code: MIT License; release v1.0.0 is archived on Zenodo, <https://doi.org/10.5281/zenodo.24726755>. Data: AACR Project GENIE Consortium, Cancer Discov 2017;7:818-831; GENIE BPC CRC v2.0-public.

Acknowledgment, as the AACR Project GENIE terms of use require: The authors would like to acknowledge the American Association for Cancer Research and its financial and material support in the development of the AACR Project GENIE registry, as well as members of the consortium for their commitment to data sharing. Interpretations are the responsibility of study authors.
