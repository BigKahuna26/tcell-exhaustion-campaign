+++
id = "s3-07"
stage = 3
kind = "analysis"
title = "Which exhaustion programs are shared between human and mouse tumours"
[flags]
requires_validation = true
requires_novelty = true
+++
Using the mouse lymphoid tier (its published Tex Pdcd1+ population and others) and one-to-one orthologs from a public resource (e.g. Ensembl/HGNC HCOP, declared), test which human CD8 state programs are conserved in mouse tumours and which are human-specific, in both directions (human program scored in mouse and vice versa).

Use the state representation the Stage 2 gate adopted (see the knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Develop on DEVELOPMENT studies; the validator replicates on held-out studies/cancers and external cohorts. Replication unit = sample/donor; require the effect in >= 3 independent studies. Say explicitly what this adds beyond Zheng et al. 2021. Verdict DISCOVERY.
