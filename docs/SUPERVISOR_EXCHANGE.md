# The worker–supervisor exchange, exercised

A real disagreement between two annotation methods, on real data, with the supervisor's
intervention and the worker's revision recorded as artefacts. Nothing here is a transcript
written after the fact: every number below is read back from a file one of these scripts wrote,
and the whole sequence re-runs with `run_exchange.py`.

**Scope: CD8 only.** Both workers annotate CD8 T cells; no CD4 pipeline is built. What that
leaves out is a number, not a shrug — see *Coverage this scope excludes* at the end.

---

## 1. What the two workers were asked, and why they could disagree

The population is the exhausted compartment of the Zheng 2021 CD8 atlas (GSE156728,
development split): **9,518 cells, 29 donors, 6 tumour types**, taken as the union of
`CD8.c11.Tex.PDCD1`, `CD8.c12.Tex.CXCL13`, `CD8.c13.Tex.myl12a` and `CD8.c14.Tex.TCF7`. The
published labels define which cells enter; they fit nothing and gate nothing.

The scientific question is the one Trenton named: is the TCF7⁺ progenitor-exhausted population a
discrete state, or the end of a continuum?

| | worker A | worker B |
|---|---|---|
| model class | partition | continuum |
| method | two-component Gaussian mixture on PCA[:15] | diffusion component 1 on the same PCA[:15] |
| cell-level product | a hard label + posterior | a position on a gradient |
| claim | the compartment contains two subsets | the compartment is one population |

Both were handed the **same frozen embedding**, so the disagreement is about the model class and
not about preprocessing. That is a deliberate scope choice and it is the main limitation of this
exercise (see §7).

### The piece of design that makes a per-cell comparison possible

Two models of different classes are not comparable cell by cell unless the contract forces them
to be. `exchange_common.py` defines one:

```
cell_id, label, model_type, score, confidence, forced_binary_call
```

`forced_binary_call` is the load-bearing column. A continuum model's claim is that no boundary
exists; asked where it would put one anyway, it must answer, and must declare in
`assignment_meta.json` that the answer is arbitrary (`forced_cut_is_arbitrary: true`). Worker B
did: its cut is the median of its coordinate, declared arbitrary, with the rationale recorded.
There is no verdict column — the same discipline the Stage 3 gate enforces.

---

## 2. Where the two assignments disagree — per cell, not in summary

`supervisor_compare.py` wrote `supervisor_r1/comparison_cells.csv` (9,518 rows) and
`disagreement_report.json`:

| quantity | round 1 |
|---|---|
| cells given opposite calls | **7,076 of 9,518 (74.3%)** |
| adjusted Rand between the two forced calls | 0.237 |
| AUROC of A's partition along B's axis | **0.062** |
| Spearman between the two model axes | −0.686 |
| cells A calls with confidence > 0.9 that B places mid-gradient | **3,578** |

The AUROC of 0.062 is the sharpest single number: **the two models order the compartment in
almost exactly opposite directions**, even though both declared they had oriented their axis by
the same progenitor-marker convention (TCF7/SLAMF6/IL7R/CCR7 minus HAVCR2/ENTPD1/TOX/LAG3). The
convention did not bind, because each model's correlation with that marker axis is weak — worker
B reported its own Spearman against it as 0.153. Two methods can both claim to be measuring
"progenitor-ness" and order the same cells in opposite directions.

The disagreement is not spread evenly. By tumour type:

| tumour type | cells | disagreeing | rate |
|---|---|---|---|
| RC | 2,562 | 2,535 | 0.990 |
| THCA | 3,405 | 2,187 | 0.642 |
| UCEC | 3,094 | 1,950 | 0.630 |
| OV | 292 | 274 | 0.938 |

---

## 3. What the supervisor did with that

Three things, all computed, none of them a judgement call.

**It re-ran the worker's script.** `rerun_worker()` executes worker A's own code in a scratch
directory and compares: `assignments sha256 identical (a95a5410fae9 vs a95a5410fae9), component
sizes identical ({'CD8_Tex_progenitor_like': 7135, 'CD8_Tex_terminal_like': 2383}), BIC table
identical`. The harness refuses an ACCEPT without a matched re-run, so `matched` has to be the
result of running something.

**It read the worker's own evidence against the worker's own claim.** Worker A offered a BIC
table as evidence for discreteness. Its minimum is at **k = 6**, the largest k tried, and BIC is
still falling there. So the worker's own model selection does not support two subsets; k = 2 was
imposed. That became an `unsupported_claims` entry quoting the claim.

**It tested whether the partition is a cell state at all.** Adjusted mutual information between
worker A's labels and each covariate:

| covariate | AMI |
|---|---|
| donor | **0.151** |
| tumour type | **0.145** |
| tissue (tumour vs adjacent normal) | 0.070 |
| published Zheng label | **0.036** |

The partition carries four times more information about which tumour a cell came from than about
any state label available. Per-tumour-type composition confirms it: the smaller component is
1.6% of THCA cells and 76.7% of OV cells; across donors it ranges from 0.0% to 99.6%.

Decision: **REVISE**, with a commissioned follow-up. Both review payloads validate against the
harness's own supervisor schema (`python harness/cli.py validate --role supervisor` → `ok: true`).

---

## 4. The commission: evidence named before it was collected

`commission.json` states the three campaign questions verbatim, names five tests, and fixes the
pass condition for each **before the tests ran**. `discriminating_tests.py` recomputes the
commission's sha256 and refuses to run if it has changed; `supervisor_resolve.py` checks it again
before applying the rule. The worker computes raw values; a separate step computes the verdict.

| question | test | pass condition, pre-declared |
|---|---|---|
| — | T0 group structure | FAIL if AMI(partition, tumour type) > 0.10 and ≥ AMI(partition, published label) |
| Q1 recover in untouched groups without changing the definition | T1 held-out transfer | margin occupancy below the one-continuum null's 5th percentile **and** both subsets in ≥70% of held-out donors |
| Q2 distinguishable from effectors *and* terminal cells beyond the defining genes | T2 gene dropout | all three AUROC ≥ 0.70 after dropping the 200 genes that define the axis |
| Q3 discrete better than continuous | T3 held-out unimodality | Silverman critical-bandwidth p < 0.05 on held-out donors (null = unimodal, not normal) |
| Q3 | T4 silhouette vs one-population null | observed > 95th percentile of the null |
| Q3 | T5 donor bootstrap | median ARI > 0.60 **and** boundary IQR < 25% of the axis range |

Cross-**study** recovery is recorded as `NOT ASSESSABLE`: GSE156728 is one study, and the
commission says so rather than substituting donors for studies.

The rule resolves to one of five outcomes, and `test_resolution_rule.py` asserts that each is
reachable and that no code path returns one the commission does not document:
`DEFINITION_REJECTED` (T0 fails), `DISCRETE_SUPPORTED`, `CONTINUUM_SUPPORTED`,
`PRESERVE_UNCERTAINTY` (mixed evidence in which T2 passes) and `EVIDENCE_INSUFFICIENT` (T2 fails,
so there is no annotation to preserve). A second identical `DEFINITION_REJECTED` with the
revision budget spent becomes `DEFINITION_REJECTED_FINAL`.

---

## 5. What came back, and what it settled

| test | round 1 (original) | verdict | round 2 (after revision) | verdict |
|---|---|---|---|---|
| T0 AMI tumour type vs published | 0.1448 vs 0.0356 | FAIL | 0.1050 vs 0.0336 | FAIL |
| T1 margin occupancy (null p5) | 0.1021 (0.0403) | FAIL | — | FAIL |
| T1 held-out donors with both subsets | 61.5% | | | |
| T2 AUROC after dropping 200 defining genes | 0.844 / 0.972 / 0.993 | **PASS** | | **PASS** |
| T3 Silverman p, held out | 0.174 (in-sample 0.060) | FAIL | | FAIL |
| T4 silhouette vs null p95 | 0.263 vs 0.137 | **PASS** | | **PASS** |
| T5 median donor-bootstrap ARI | 0.288 (IQR of boundary 0.185) | FAIL | | FAIL |

Two results are worth stating plainly.

**The discreteness evidence does not hold up.** The Silverman test, whose null is unimodality
rather than normality, does not reject one mode on held-out donors (p = 0.174) — and does not
reject it in-sample either (p = 0.060), on the very axis the split was fitted to. Donor
bootstrapping returns a median ARI of 0.288: resample the donors and the partition largely
changes. T4 passes, but a single-Gaussian null is the weakest of the three discreteness tests.

**The one thing that did survive is informative.** T2 passed: after dropping the 200 genes most
correlated with the axis, A's two groups are still separable (AUROC 0.844) and both are strongly
separable from conventional cytotoxic effectors (0.972, 0.993, n = 23,763 effector cells).
*What* those defining genes are is the finding: `HSPA1A, EEF1A1, GAPDH, TYMS, HSPB1, BAG3,
UBE2C, KIAA0101, MKI67, STMN1, ZWINT` — heat-shock and cell-cycle genes. Worker A's
"progenitor vs terminal" axis is substantially a stress-and-proliferation axis.

Resolution, computed by `supervisor_resolve.py` from the pre-declared rule: **DEFINITION_REJECTED**.

---

## 6. What the exchange changed

The worker revised the method, not just the wording: `worker_a_revision.py --stage refit`
rebuilt the embedding with per-donor centring and refitted the same model class.

| | before | after revision |
|---|---|---|
| cells whose side changed | — | **706 of 9,518 (7.4%)**, ARI 0.704 |
| AMI vs tumour type | 0.1448 | **0.1050** |
| AMI vs donor | 0.1512 | 0.1329 |
| component sizes | 7,135 / 2,383 | 7,297 / 2,221 |
| cells with opposite calls from the two models | 7,076 (74.3%) | **3,104 (32.6%)** |
| AUROC of A's partition along B's axis | 0.062 | **0.870** |
| supervisor re-run of the revision | — | sha256 identical, BIC table identical |

The donor correction cut the confounding by 27% and **reversed the headline disagreement**: after
it, the two models order the compartment the same way (AUROC 0.062 → 0.870) and agree on two
thirds of cells. The disagreement that remains is the interesting one — where to cut, not which
way the axis runs.

It still did not clear the bar. AMI vs tumour type fell to 0.105, just above the pre-declared
0.10, and the resolution was DEFINITION_REJECTED a second time. With `max_revisions = 2` spent,
`supervisor_resolve.py --previous-resolution` returns **DEFINITION_REJECTED_FINAL**, whose
required change is to carry the uncertainty rather than resolve it.

**The final annotation** (`worker_a_final/`) therefore reports:

- the graded score as the primary column — `primary_annotation: "score (graded); the discrete
  labels are not established as cell states and are kept only as forced_binary_call"`;
- an explicit unresolved band of **535 cells** (posterior < 0.90) that the evidence cannot place:
  6,967 progenitor-like / 2,016 terminal-like / **535 unresolved**;
- `forced_binary_call` retained for any downstream task that needs a two-way call, with the
  declaration that it is an operational threshold and not a state boundary.

**What changed, in one line:** two named CD8 states reported with mean posterior 0.988 became a
graded score with 535 cells explicitly unplaced, after a donor correction that moved 706 cells and
flipped the direction of the axis the two methods disagreed about. Had the exchange not run, the
campaign would have carried forward a two-state annotation whose main axis is heat-shock and
cell-cycle genes and whose composition tracks tumour type.

---

## 7. Deviations and limits, stated

1. **Shared embedding.** Both workers used the same PCA. Real competing workers would preprocess
   differently; that variance is not represented here.
2. **Cross-study recovery not assessable.** One study on the development side. Q1 is answered on
   held-out donors and leave-one-tumour-type-out only, and the artefacts say so.
3. **The donor correction is a fixed effect, not integration.** Per-donor centring removes donor
   location shifts; it is not Harmony/scVI and does not address donor-specific covariance.
4. **T4's null is a single Gaussian**, which understates a skewed one-population null; it is the
   weakest of the three discreteness tests and it is the one that passed.
5. **Worker B's coordinate is tail-dominated**: half its cells sit inside 1.8% of its range. The
   supervisor flagged this as a required change; worker B was not re-run with a rank coordinate.
6. **One compartment, one dataset.** Nothing here tests the mechanism on a second population.
7. **No CD4.** Deliberate.

### Coverage this scope excludes

From the full human lymphoid tier (1,582,907 cells): CD8 labels cover **487,368** cells
(`Lym T CD8+/GZMK+` 355,853, `CD8+/GZMB+` 118,223, `CD8+/ISG15+` 13,292). The non-CD8 T cell
compartment that a CD8-only scope leaves out is **387,939 cells** — `Lym T CD4+/IL7R+` 189,321,
`Lym Treg FOXP3+` 157,648, `Lym Tfh CXCL13+` 40,970.

---

## 8. Files

| artefact | what it is |
|---|---|
| `worker_a/`, `worker_b/` | round-1 submissions (assignments + meta) |
| `supervisor_r1/comparison_cells.csv` | 9,518 rows: both models' calls, agreement, band |
| `supervisor_r1/disagreement_report.json` | where the disagreement sits + the supervisor's checks |
| `supervisor_r1/commission.json` | the follow-up, with the rule fixed and hashed |
| `supervisor_r1/supervisor_review.json` | the review, valid against the harness schema |
| `followup_F1/discriminating_tests.json` | raw values of T0–T5 |
| `followup_F1/resolution_round1.json` | the rule applied → DEFINITION_REJECTED |
| `worker_a_r2/revision_report.json` | what the revision changed, per cell |
| `supervisor_r2/`, `followup_F2_after_revision/` | the same cycle on the revision |
| `worker_a_final/` | the uncertainty-preserving annotation |

Re-run everything:

```bash
python $CAMPAIGN_REPO/campaign/exchange/run_exchange.py \
    --h5ad $TCELL_DATA/benchmarks/GSE156728/GSE156728_CD8T_development.h5ad \
    --out $CAMPAIGN_STATE/exchange
```
