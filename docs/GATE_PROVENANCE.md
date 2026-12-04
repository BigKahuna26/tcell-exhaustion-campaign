# What the gate read, and how close the decision was

Re-scored the card-to-export smoke-test submission with the current scorer, which now records its
inputs and the margin to every frozen bar. **No threshold was changed.**

## 1. Inputs behind the verdict

| file | sha256 (first 12) | rows | bytes |
|---|---|---|---|
| `annotation_stability.csv` | `49ca62b57cb3` | 9 | 519 |
| `defining_gene_dropout.csv` | `9ca6bba26869` | 3 | 164 |
| `hypotheses.csv` | `3dd4fc05dc5e` | 3 | 1965 |
| `regulator_calls.csv` | `7fc8f9c41f2b` | 3 | 213 |
| `reproducibility.csv` | `202a544dbf02` | 429 | 14158 |
| `study_bias_control.csv` | `22a335cf8e48` | 3 | 166 |

**Producing attempt:** the worker run of card `s3-03` on repo `brief-revision` @ `2564213`,
Januszyk human lymphoid development split, 354,533 CD8 development cells, comparison
`cd8_tex_eff` vs `cd8_te_conv` (27,669 cells each).

**Split: `None`.** The submission tables carry no `split` column, so **the gate cannot confirm which**
**split produced them.** The worker states development-only in prose and the counts are consistent
with it, but that is an unverified assertion from the gate's point of view. Submissions should
carry the split in the tables; recorded here rather than asserted away.

## 2. Verdict

Scorer exit 0, `passed: true`, 3 of 3 candidates advancing (TOX, BATF, PRDM1), all five J criteria
passing on each. This is the **card-compliant** submission with `direction` left empty — the same
submission that raised `ScoringError` before the B17 fix. The fix is validated on the real file,
not only on fixtures.

## 3. Margin to each frozen bar

| candidate | J1 tumour types | J2 donors | J3 retained | J4 vs null p95 | J5 variants |
|---|---|---|---|---|---|
| CAND001 TOX | 14 / 3 | 110 / 5 | 1.0078 / 0.5 | 1.9993 / 0.4071 | 3 / 2 |
| CAND002 BATF | 14 / 3 | 110 / 5 | 1.0046 / 0.5 | 2.0138 / 0.4280 | 3 / 2 |
| CAND003 PRDM1 | 14 / 3 | 110 / 5 | 1.0088 / 0.5 | 2.0986 / 0.4288 | 3 / 2 |

`near_threshold` is **empty**: no criterion sits within 25% of its bar.

**J3 is a pass that means little.** Retained fraction is 1.005-1.009 because the statistic is
per-gene, so removing other genes cannot change it. The scorer now flags this as
`uninformative_if_per_gene: true` rather than letting a trivial 1.0 read as strong evidence.

## 4. Could a plausible confound flip the decision?

Using the submission's own sensitivity analyses, applied to J4, the tightest real criterion:

| confound | effect retained | worst case vs null p95 | verdict |
|---|---|---|---|
| depth + cell-cycle matched resampling | 0.80-0.89 | 1.60-1.68 vs 0.41-0.43 | still clears |
| dominant study (GSE167036) removed | 0.95-0.96 | 1.90-1.99 vs 0.41-0.43 | still clears |

**The effect would have to retain less than ~20.4% to fail J4** (20.4% TOX, 21.3% BATF, 20.4%
PRDM1). Measured retention is 79-96%, so no confound the submission tested comes close to
flipping it, in either direction.

**One sharp caveat, and it is the reason this check is worth running.** The worker's *first* pass
at those same controls returned retention **0.08-0.25** — below the 0.204 flip point. Those
numbers were wrong: `pseudobulk(genes=...)` was renormalising against the gene list passed to it
(defect B19). Had they stood, J4 would have **failed and this candidate would have been rejected**
— a false negative produced by an infrastructure bug, reported as an honest biological negative.
The margin analysis does not protect against that; only fixing the normalisation did.

**J5 is tightest in relative terms**: 3 of 3 annotation variants against a bar of 2. Dropping one
variant still passes; dropping two fails. The three variants reuse the same patients, so they are
sensitivity checks rather than independent replication — stated in the submission and not
laundered into J5's favour.
