+++
id = "s1-03"
stage = 1
kind = "analysis"
title = "Reproduce Fig. 2h marker dot plot and Supplementary Table 6 lymphoid markers"
+++
Using the full lymphoid tier (raw counts; normalise log1p CP10k yourself, state it), reproduce the
Fig. 2h dot plot (one population-defining gene per subpopulation: RGS13, BANK1, IGHM, KLRD1, JCHAIN,
IL7R, GZMB, GZMK, ISG15, CXCL13, FOXP3 -- check against Supplementary Table 6/7) and recompute
one-vs-rest markers per subpopulation on DEVELOPMENT studies only (`obs.split == "development"`),
with the donor/sample as the replication unit (pseudobulk or a sample-aware test). Report the overlap
of your top-20 markers with Supplementary Table 6 per subpopulation. Verdict REPRODUCTION. If the
dot plot's ordering or the markers do not reproduce, say which and how far off.
