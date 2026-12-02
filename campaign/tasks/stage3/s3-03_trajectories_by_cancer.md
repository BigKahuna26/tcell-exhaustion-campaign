+++
id = "s3-03"
stage = 3
kind = "analysis"
title = "Do exhaustion trajectories differ between malignancies?"
[flags]
requires_validation = true
requires_novelty = true
+++
Compare the distribution of cells along the progenitor-to-terminal axis, and branch structure if any, across cancer types, at the sample level, controlling for study, tissue site and sorting. Distinguish a different PATH (different intermediate states or genes) from a different POSITION (more cells further along the same path).

Use the state representation the Stage 2 gate adopted (see the knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Develop on DEVELOPMENT studies; the validator replicates on held-out studies/cancers and external cohorts. Replication unit = sample/donor; require the effect in >= 3 independent studies. Say explicitly what this adds beyond Zheng et al. 2021. Verdict DISCOVERY.
