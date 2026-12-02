+++
id = "s1-01"
stage = 1
kind = "analysis"
title = "Reproduce Supplementary Table 8 lymphoid enrichments (Fig. 3a-c)"
[flags]
requires_validation = false
+++
Reproduce the lymphoid rows of Januszyk et al. Supplementary Table 8 (tumour vs non-malignant, stage
3/4 vs 1/2, non-responders vs responders) from `$TCELL_DATA/januszyk2026/metadata/tme_atlas_human_metadata.csv.gz`,
implementing in Python the method of the authors' `subpopulationEnrichment.R` (copy in
`reproduction/januszyk2026/subpopulationEnrichment.R`): per-sample proportions within lineage,
samples with <= 30 lineage cells dropped, sqrt(cells) weights, Kish effective n, weighted Welch t-test,
BH within lineage, delta-method CI on log fold. Compare every lymphoid row to the R output already
computed pre-hackathon (`reproduction/januszyk2026/supp_table8_full_precision.csv`) and to
the published Supplementary Table 8 (`$TCELL_DATA/literature/supplementary/januszyk2026/`). Report
max absolute differences. Verdict REPRODUCTION. Deliver a tidy CSV and a forest plot of the lymphoid rows.

Notes from the pre-hackathon dry run:
- Hit criterion: brief Part 2, Stage 1 (within 10% for fold changes and proportions, same direction and
  significance). Gold values: rows of `literature/reproduction_targets.csv` with paper januszyk2026 and
  Supplementary Table 8 / Fig. 3a-c.
- Crosswalk: the R output says comparison "Tumor vs Adjacent" and lineage "Lym"; the published xlsx calls the
  same comparison sheet "Tumor vs Non-malignant" and the lineage "Lymphoid", with group-specific column
  headers per sheet. Build the mapping explicitly and list it in analyst_supplied.
- The R script floors P at 2.2e-16 AFTER BH adjustment; the published table floors before, so a few BH P
  values differ (e.g. 8.07e-16 published vs 2.2e-16). Report it; it is not a reproduction failure.
- `supp_table8_reproduced_from_metadata.csv` is display-rounded (signif 3-4); compare numerically against
  `reproduction/januszyk2026/supp_table8_full_precision.csv`.
- This is a whole-atlas reproduction: AGENTS.md rules 3 and 7 do not apply (no split, the authors' filters).
