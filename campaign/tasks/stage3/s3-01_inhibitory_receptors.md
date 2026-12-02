+++
id = "s3-01"
stage = 3
kind = "analysis"
title = "Inhibitory receptors and receptor co-expression across exhaustion states"
[flags]
requires_validation = true
requires_novelty = true
+++
Are there under-appreciated inhibitory receptors, or receptor combinations, associated with distinct exhaustion programs (progenitor maintenance vs terminal differentiation)? Build the receptor set from a public, citable source (e.g. HGNC/UniProt immune inhibitory receptor families with ITIM/ITSM motifs) declared in analyst_supplied, not from memory of the usual suspects. Quantify per-state expression and co-expression at the sample level, and rank receptors by state specificity relative to PDCD1/HAVCR2/LAG3/TIGIT as reference points. Transcript is not surface protein: phrase results as transcriptional association.

Use the state representation the Stage 2 gate adopted (see the knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Develop on DEVELOPMENT studies; the validator replicates on held-out studies/cancers and external cohorts. Replication unit = sample/donor; require the effect in >= 3 independent studies. Say explicitly what this adds beyond Zheng et al. 2021. Verdict DISCOVERY.
