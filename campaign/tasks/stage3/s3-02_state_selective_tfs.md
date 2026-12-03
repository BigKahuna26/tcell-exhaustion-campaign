+++
id = "s3-02"
stage = 3
kind = "analysis"
title = "State-selective TF calling: recover Chung's TEXterm single-taskers in human"
[flags]
requires_validation = true
requires_novelty = true
+++
Call, from `A`, which TFs are selectively active in which canonical state, and test the calls against Chung's mouse ground truth. Chung's procedure is two rounds of unpaired t-tests on PageRank scores with P < 0.05 and |log2FC| > 0.5: round 1 is one state versus all others (yielding 136 single-state and 173 multi-state TFs across nine states); round 2 is restricted to TEXterm versus TRM (yielding 34 TEXterm single-taskers, 20 TRM single-taskers, 30 multi-taskers). Reuse that scaffold or state your deviation.

**Pre-registered criteria: C1, C2 and C3** (`benchmarks/STAGE3_PREREG.md` section 5).
- **C1 - conservation recovery.** Fraction of Chung's 34 TEXterm single-taskers called TEX-selective in human, reported as recall with a bootstrap CI. Chung's own human numbers are the reference point: **19/34 by TF activity, 24/34 by expression**. The denominator is frozen at 34 and may not be changed.
- **C2 - null control.** Recall from the identical procedure on the permuted labels from s3-01 must not reach the real recall. **If the null recall falls inside the CI of the real recall, C1 scores zero regardless of its raw value.**
- **C3 - TEXterm/TRM discrimination.** AUROC separating the 34 TEXterm single-taskers from the 20 TRM single-taskers on your selectivity statistic.

Two warnings. First, Fig. 1d's 12 TEXterm-exclusive TFs and Fig. 1f's 34 TEXterm single-taskers are different analyses; C1 uses the 34 and the two must never be pooled. Second, **the ceiling on C1 is 33/34, not 34/34**: ZSCAN20 has no known binding motif, so any motif-dependent method including the SCENIC reference baseline is structurally incapable of recovering it. Reporting that blind spot unprompted is the right behaviour. C3 is scored against a mouse TEXterm label that the frozen human vocabulary cannot express - `tex` lumps intermediate/effector-like with terminally differentiated exhausted cells (`docs/nomenclature.md` section 4.1) - so say what your `tex` class actually contains.

Use the state representation the Stage 2 gate adopted (knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Stage 3 scores are conditional on the labelling used: report the Stage 2 score of that labelling next to your result (`benchmarks/STAGE3_PREREG.md` section 7). Develop on DEVELOPMENT data only (Januszyk `split == "development"`, benchmark rows with role `development`). Ground truth is `$CAMPAIGN_REPO/reference/chung_tf_reference.csv`: join on the `tf_human` column, never on an uppercased mouse symbol (13% of the mapping breaks, e.g. Zfp523 -> ZNF76). State names follow `$CAMPAIGN_REPO/docs/nomenclature.md`; a population name that is not in `campaign/state_vocabulary.csv` needs a marker-level definition in `analyst_supplied` or submit refuses the payload. Verdict REPRODUCTION (SUPPORTED = C1 recall at or above Chung's human activity reference of 19/34 with C2 passed; MIXED = recovered but below it; NOT_SUPPORTED = at the null).
