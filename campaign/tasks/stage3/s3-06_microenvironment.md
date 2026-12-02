+++
id = "s3-06"
stage = 3
kind = "analysis"
title = "Which stromal and immune populations co-occur with particular exhaustion programs"
[flags]
requires_validation = true
requires_novelty = true
+++
Using the full TME tier and the all-cell metadata, relate per-sample exhaustion-state composition to the abundance of myeloid, fibroblast, endothelial and mural subpopulations (unsorted samples only), with study as a random effect or within-study analysis. Ligand-receptor inference may follow, but co-abundance is the primary readout and correlation is not interaction.

Use the state representation the Stage 2 gate adopted (see the knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Develop on DEVELOPMENT studies; the validator replicates on held-out studies/cancers and external cohorts. Replication unit = sample/donor; require the effect in >= 3 independent studies. Say explicitly what this adds beyond Zheng et al. 2021. Verdict DISCOVERY.
