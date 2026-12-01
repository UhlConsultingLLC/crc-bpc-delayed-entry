# Outputs

The study's result tables and figure are not in this repository. A review after the analysis found that one of the
tables (survival at fixed times) could let a count below 11 be worked out, so the tables stay private. The results
are reported from the privacy-checked tables on the study page,
<https://uhlconsultingllc.com/research/colorectal-sequencing-delay/>, and in the results note, <https://doi.org/10.5281/zenodo.24726916>.

When the code runs on the real data, `python -m crcbpc.outputs` writes the publishable tables and figure here, and
git ignores them. Drafts that might contain unsuppressed numbers go in `outputs/private/`.
