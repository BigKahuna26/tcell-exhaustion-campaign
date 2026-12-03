+++
id = "s3-06"
stage = 3
kind = "analysis"
title = "Cross-cancer and donor replication of every Stage 3 call on this branch"
[flags]
source_task_ids = ["s3-02", "s3-03", "s3-04", "s3-05"]
requires_validation = true
+++
Take the TF calls, network edges, receptor edges and programs produced by s3-02 to s3-05 on this branch and try to break them by resampling. This task owns the two robustness criteria for the whole stage; it does not generate its own candidates.

**Pre-registered criteria: C4 and C5** (`benchmarks/STAGE3_PREREG.md` section 5).
- **C4 - cross-cancer replication.** Leave-one-tumour-type-out. Report the fraction of called TFs (and edges, and programs) that replicate in a pre-specified majority of held-out tumour types. Pre-specify the majority threshold and the tumour-type list in your plan, before running, and record them in `commands_run`.
- **C5 - donor robustness.** Bootstrap over donors; a call survives only if it holds under donor resampling. This is the guard against a single patient carrying a TF.

Report per-candidate outcomes, not a single headline rate: the input list with its source task, the leave-one-out replication fraction, the donor-bootstrap survival fraction, and a pass/fail against the thresholds you pre-specified. Candidates that fail are reported as failed, with their numbers - a negative result is a result, and a Stage 3 report that lists only survivors is incomplete.

Replication unit is the tumour type for C4 and the donor for C5; cells are never replicates. State n per group first. Where a candidate came from the Januszyk atlas, the held-out tumour types come from the development split only; validation-role benchmark data is the validator's, not yours.

Use the state representation the Stage 2 gate adopted (knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Stage 3 scores are conditional on the labelling used: report the Stage 2 score of that labelling next to your result (`benchmarks/STAGE3_PREREG.md` section 7). Develop on DEVELOPMENT data only (Januszyk `split == "development"`, benchmark rows with role `development`). Ground truth is `$CAMPAIGN_REPO/reference/chung_tf_reference.csv`: join on the `tf_human` column, never on an uppercased mouse symbol (13% of the mapping breaks, e.g. Zfp523 -> ZNF76). State names follow `$CAMPAIGN_REPO/docs/nomenclature.md`; a population name that is not in `campaign/state_vocabulary.csv` needs a marker-level definition in `analyst_supplied` or submit refuses the payload. Verdict CONTROL (SUPPORTED = C4 and C5 run on every candidate from s3-02 to s3-05 with per-candidate numbers and pre-specified thresholds).
