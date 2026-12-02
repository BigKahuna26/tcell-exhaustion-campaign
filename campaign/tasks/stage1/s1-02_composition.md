+++
id = "s1-02"
stage = 1
kind = "analysis"
title = "Reproduce Fig. 2b/2h composition: lymphoid subpopulation abundance across cancers"
+++
From the full lymphoid tier (`$TCELL_DATA/januszyk2026/full/januszyk_human_lymphoid_full.h5ad`, read
obs only -- do not load X) and the all-cell metadata, reproduce (a) the 11 lymphoid subpopulation
counts and the lymphoid total (paper legend: n = 1,580,785; deposit: 1,582,907 -- explain or bound
the difference), (b) the per-cancer distribution of lymphoid subpopulations among TUMOUR samples (Fig.
2h bottom; Fig. 2c used unsorted samples only -- check which filter reproduces the published panel),
(c) samples per cancer (Fig. 2b). Compare to the gold values in `literature/reproduction_targets.csv`
and to Supplementary Tables 2-4. Verdict REPRODUCTION. Deliver tables and the stacked-bar panel.
