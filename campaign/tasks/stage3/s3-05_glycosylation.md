+++
id = "s3-05"
stage = 3
kind = "analysis"
title = "Glycosylation-related transcriptional programs and exhaustion states"
[flags]
requires_validation = true
requires_novelty = true
+++
Are glycosylation-related gene programs (glycosyltransferases, glycosidases, nucleotide-sugar supply and transport, glycan-binding receptors; build the gene list from a public curated resource such as KEGG/Reactome glycan pathways or GlycoGene databases, declared in analyst_supplied) associated with specific exhaustion states? Use expression-matched null gene sets. Transcript is not glycan: no claim about glycan structures.

Use the state representation the Stage 2 gate adopted (see the knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Develop on DEVELOPMENT studies; the validator replicates on held-out studies/cancers and external cohorts. Replication unit = sample/donor; require the effect in >= 3 independent studies. Say explicitly what this adds beyond Zheng et al. 2021. Verdict DISCOVERY.
