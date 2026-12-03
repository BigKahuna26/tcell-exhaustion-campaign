+++
id = "s3-07"
stage = 3
kind = "analysis"
title = "Perturb-seq-ready shortlist: a ranked, actionable TF list sized as a real screen"
[flags]
requires_validation = true
requires_novelty = true
+++
Turn this branch's surviving candidates into a ranked list a wet lab could order on Monday. Each entry carries the TF, the predicted direction of its effect, the state selectivity it is predicted to have, the evidence that selected it, and whether it is already in `reference/chung_tf_reference.csv`.

**Pre-registered criterion: C7** (`benchmarks/STAGE3_PREREG.md` section 5). The list must be sized and formatted as a Perturb-seq design. Chung's own screen was **19 TF genes, 4 guides per target distributed over 2 dual-guide constructs** (a 40-vector library: 76 TF-gRNAs plus 4 scramble controls), read out on **17,257 Clone-13 cells with unique gRNA expression**. A shortlist materially larger than 19 is not actionable and does not satisfy C7. Rank, then cut, and say what the cut costs.

Only candidates that passed C2, C4 and C5 (s3-06) are eligible. Mark each entry as recovery or residual: recovery of a Chung TF validates the method and is reported as such; **the ranked residual is the actual output of Stage 3** (pre-registration section 6). Include the positive controls you would run, and say which entries you expect to fail and why - Chung's own screen found most of 19 targets reduced TEXterm frequency, but with effects from about 90% (Hic1, Stat3, Prdm1, Ikzf3) down to 25-40% and not always significant, so a shortlist with no predicted failures is miscalibrated.

State for every entry which states it is predicted to distinguish, and be specific about the limit: a human `tex`-selective prediction is not a TEXterm-selective prediction, because `tex` lumps intermediate/effector-like with terminally differentiated exhausted cells (`docs/nomenclature.md` section 4.1). Chung's therapeutic result turns on exactly that distinction - sparing TRM while removing TEXterm - so an entry that cannot separate them should say so rather than imply the mouse result transfers.

Use the state representation the Stage 2 gate adopted (knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Stage 3 scores are conditional on the labelling used: report the Stage 2 score of that labelling next to your result (`benchmarks/STAGE3_PREREG.md` section 7). Develop on DEVELOPMENT data only (Januszyk `split == "development"`, benchmark rows with role `development`). Ground truth is `$CAMPAIGN_REPO/reference/chung_tf_reference.csv`: join on the `tf_human` column, never on an uppercased mouse symbol (13% of the mapping breaks, e.g. Zfp523 -> ZNF76). State names follow `$CAMPAIGN_REPO/docs/nomenclature.md`; a population name that is not in `campaign/state_vocabulary.csv` needs a marker-level definition in `analyst_supplied` or submit refuses the payload. Verdict DISCOVERY (SUPPORTED = a ranked list of <= 19 entries, every entry C2/C4/C5-clean, with direction, state selectivity, recovery-or-residual status and predicted failures).
