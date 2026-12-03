+++
id = "s3-04"
stage = 3
kind = "analysis"
title = "TF -> receptor regulatory map over the frozen inhibitory and costimulatory panel"
[flags]
source_task_ids = ["s3-01"]
requires_validation = true
requires_novelty = true
+++
Produce signed, high-confidence regulatory edges from TFs onto the frozen receptor panel, and say for each edge which state it operates in and in which direction. This is the layer that connects a TF catalogue to something a protein engineer can act on.

**Pre-registered criterion: C6** (`benchmarks/STAGE3_PREREG.md` section 5). **C6 is deliberately left unimplemented in the reference baseline, so there is nothing to beat and no template to copy.** Precision is assessed against CollecTRI prior edges as a weak positive control - weak because a prior edge is a published claim, not a measurement in this tissue, and absence from the prior is not evidence against an edge. Report precision against the prior and the count of edges that are not in it, separately.

The receptor panel is frozen in the pre-registration and may not be extended: inhibitory PDCD1, HAVCR2, LAG3, TIGIT, CTLA4, BTLA, CD160, CD244, VSIR; terminal/ectoenzyme ENTPD1, NT5E, CD101, CD38; costimulatory TNFRSF9, TNFRSF18, TNFRSF4, ICOS, CD28; trafficking/residency CXCR6, CX3CR1, CCR7, SELL, S1PR1, ITGAE, ITGA1; cytokine IL7R, IL2RB, IL21R, IL10RA, TGFBR2.

Three panel members carry a trap worth stating in the result. CD101 and CX3CR1 run in opposite directions between Masopust's intermediate/effector-like and terminally differentiated exhausted subsets, both of which sit inside the single benchmark state `tex`, so an edge onto either is an edge onto a mixture. CX3CR1 additionally marks TEMRA, which this vocabulary routes to `effector` (`docs/nomenclature.md` section 4.2). Standing rule 6 is binding here: transcript is not protein and co-expression is not regulation. Every edge is a candidate for perturbation, phrased that way.

Use the state representation the Stage 2 gate adopted (knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Stage 3 scores are conditional on the labelling used: report the Stage 2 score of that labelling next to your result (`benchmarks/STAGE3_PREREG.md` section 7). Develop on DEVELOPMENT data only (Januszyk `split == "development"`, benchmark rows with role `development`). Ground truth is `$CAMPAIGN_REPO/reference/chung_tf_reference.csv`: join on the `tf_human` column, never on an uppercased mouse symbol (13% of the mapping breaks, e.g. Zfp523 -> ZNF76). State names follow `$CAMPAIGN_REPO/docs/nomenclature.md`; a population name that is not in `campaign/state_vocabulary.csv` needs a marker-level definition in `analyst_supplied` or submit refuses the payload. Verdict DISCOVERY (SUPPORTED = signed edges that pass the C2 null, carry a direction, and reach a stated precision against the CollecTRI prior).
