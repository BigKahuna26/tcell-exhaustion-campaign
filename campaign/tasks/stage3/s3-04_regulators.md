+++
id = "s3-04"
stage = 3
kind = "analysis"
title = "Candidate transcriptional regulators of progenitor maintenance vs terminal differentiation"
[flags]
requires_validation = true
requires_novelty = true
+++
Infer transcription-factor activity (e.g. regulon or target-gene-set scoring from a published, citable resource) along the exhaustion axis. Report candidates whose activity, not just mRNA, separates progenitor from terminal states consistently across studies. Co-expression is not regulation: phrase results as candidate regulators for perturbation.

Use the state representation the Stage 2 gate adopted (see the knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Develop on DEVELOPMENT studies; the validator replicates on held-out studies/cancers and external cohorts. Replication unit = sample/donor; require the effect in >= 3 independent studies. Say explicitly what this adds beyond Zheng et al. 2021. Verdict DISCOVERY.
