# Scripts

The analysis runs in this order, from the repository folder. Each step reads what the step before it wrote to the work folder. That folder receives row-level files, so it must be on local disk, outside this repository and outside OneDrive or any other cloud-synced folder; the code checks this and stops if it isn't. For the real data, `<clinical>` and `<genomic>` are the two download folders; the made-up fixture has both in `fixtures/synthetic_v1`.

The author's run checklist, with the exact commands and what to expect at each step, isn't published; the steps below are the same sequence.

Before any of this, `Rscript scripts/sap_to_pdf.R` writes the analysis plan as the PDF to upload with the registration.

1. `download_synapse_folder.py`: get the data under its terms, then record it in `docs/provenance_log.md`. It refuses the clinical and genomic folders until the README has the plan's OSF link.

   Then, before anything else, check the download: `python -m crcbpc.check_download <clinical> <genomic> <work>` (files, checksums, columns, coded values, links, units and a trial build; it stops on anything that would break the analysis), then `Rscript scripts/r_check_download.R <clinical> <genomic> <work>` (R sees the same rows).
2. `Rscript scripts/r_build.R <clinical> <genomic> <work>`: the R build of the analysis cohort, and the genieBPC build, for design check D4. No outcome is analyzed.
3. `python -m crcbpc.design <clinical> <work> --genomic <genomic>`: design checks D2, D1 and D4. It saves the D4 audit and the Python build of the analysis cohort.

   Then the go or no-go before any outcome is analyzed: `python -m crcbpc.gates design <clinical> <work> --genomic <genomic>`.
4. `Rscript scripts/r_passes.R <work>`: passes 1 and 2 in R. It stops if step 3 hasn't run.
5. `python -m crcbpc.passes <work>`: passes 1 and 2 in Python, and the reconciliation log comparing them with R. Then `python -m crcbpc.gates reconcile <work>`: it stops if R and Python disagree.
6. `Rscript scripts/r_adjusted.R <work>`: pass 3a, the covariate-adjusted Cox models.
7. `Rscript scripts/r_weighted.R <work>`: pass 3b, the IPTW-weighted curves, with the balance table.
8. `Rscript scripts/r_assumptions.R <work>`: SA5 (proportional hazards) and SA6 (quasi-independence).
9. `Rscript scripts/r_secondary.R <work>`: S1, S2 and the sensitivity analyses that rerun the passes (SA1–SA4, SA7–SA9). It stops unless its patients are the ones step 3 counted for D1. S3 is descriptive: `crcbpc.secondary.public_s3()`.

10. `python -m crcbpc.outputs <clinical> <work> <outputs> --genomic <genomic>`: the publishable tables and figure (flow, counts, risk table, curves, estimates, contrasts, S3, `figure_km.svg`). Counts of 1–10 are hidden, and so is any count that could be worked out by subtracting published ones; the step stops if its rules aren't enough, then reads every file back (`check_outputs`). For the real data, `<outputs>` is this repository's `outputs/` folder; results from the made-up fixture may not be written there.

Steps 4 and 6–10 each stop if step 3 hasn't run.

The OMOP tables (plan section 4d): `python -m crcbpc.omop <clinical> <work> --genomic <genomic>` maps the analysis cohort to six OMOP CDM v5.4 tables, using the standard concepts in `sql/omop_concepts.yml`, runs the conformance checks (it stops if one fails), lists every value left at concept 0, and writes `omop_*.parquet` to the work folder. Those files are row-level: they stay local.

R isn't on the PATH on every machine. If `Rscript` isn't found, call it by its full path, for example `C:\Users\<you>\AppData\Local\Programs\R\R-4.6.2\bin\Rscript.exe`. If Windows refuses `Rscript.exe` ("An Application Control policy has blocked this file"), `bin\x64\Rterm.exe --no-echo --no-restore --file=<script> --args <arguments>` does the same job.
