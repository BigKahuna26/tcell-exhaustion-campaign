+++
id = "s1-04"
stage = 1
kind = "analysis"
title = "Re-derive the lymphoid sub-annotation and explain why only three CD8 states"
+++
The deposited embeddings are full-atlas embeddings, not the lymphoid-specific embedding of Fig. 2h.
Re-integrate lymphoid cells from DEVELOPMENT studies (Harmony on sample or study, following the
Methods in `literature/digests/digest_januszyk2026.md`: per-dataset log-normalisation, 2,000 HVGs,
PCA, Harmony), cluster at several resolutions, and compare to the Januszyk labels (ARI, NMI, per-label
best-match recovery). Then answer: at what resolution do the three published CD8 states emerge, what
further CD8 structure appears at higher resolution, and is it stable across random seeds and
subsamples? This establishes the reproducible baseline for Stage 2. Start on the small tier
(`$TCELL_DATA/januszyk2026/small/`) to debug; final numbers on the full development set. Verdict BASELINE.
