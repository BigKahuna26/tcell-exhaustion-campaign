+++
id = "s3-90"
stage = 3
kind = "report"
title = "Discovery report for this branch"
[flags]
source_task_ids = ["s3-01", "s3-02", "s3-03", "s3-04", "s3-05", "s3-06", "s3-07", "s3-08"]
+++
Write this branch's discovery report (markdown artifact) from accepted Stage 3 results and their
follow-ups only. Organise it around the pre-registered criteria of `benchmarks/STAGE3_PREREG.md`, and
open with the three numbers that condition everything else: the Stage 2 score of the labelling the
branch used, the C1 recall against Chung's 34 TEXterm single-taskers with its bootstrap CI, and the
C2 permutation-null recall beside it.

For each candidate finding: the claim, effect size at the sample level, number of studies, the C4
leave-one-tumour-type-out and C5 donor-bootstrap outcomes from s3-06, validation decision, novelty
decision with identifiers, whether it is a recovery of `reference/chung_tf_reference.csv` or part of
the ranked residual, what it adds beyond Zheng et al. 2021 and beyond Chung's mouse catalogue, and
one concrete experiment that would test it. Close with the s3-07 shortlist as it stands.

List refuted and inconclusive candidates too, and the control tally (positives recovered, negatives
leaked, with denominators). Report which `reference/chung_tf_reference.csv` TFs were filtered out
before inference began (s3-01) - a recall denominator is not interpretable without it - and state
plainly that C1's ceiling is 33/34 for any motif-dependent method because ZSCAN20 has no known
binding motif. Where a result rests on the benchmark's `tex` state, say that it lumps
intermediate/effector-like with terminally differentiated exhausted cells, so it is not the TEXterm
class Chung's therapeutic claim is built on (`docs/nomenclature.md` section 4.1).

Every population name in the report that is not in `campaign/state_vocabulary.csv` carries its
marker-level definition, as Masopust Box 2 asks. Verdict NONE.
