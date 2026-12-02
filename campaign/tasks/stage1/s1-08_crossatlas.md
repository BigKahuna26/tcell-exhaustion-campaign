+++
id = "s1-08"
stage = 1
kind = "analysis"
title = "Cross-atlas concordance: Januszyk CD8 labels vs Zheng 2021 and ProjecTILs states"
[flags]
requires_validation = true
+++
Transfer labels from the Zheng 2021 DEVELOPMENT cancers and from the ProjecTILs human CD8 reference
onto Januszyk CD8 cells from DEVELOPMENT studies (any standard method; declare it), and tabulate
co-incidence (Januszyk label x reference state), as Januszyk Extended Data Fig. 6 did for other
lineages. Expected: GZMB+ maps mostly to Tex/terminal states, GZMK+ splits across memory/Tpex-like
states. Quantify per study so a single study cannot drive the table. Remember the known failure mode:
references without a Tpex class call memory cells Tpex. Verdict BASELINE.
