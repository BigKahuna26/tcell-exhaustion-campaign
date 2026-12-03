# Gates: what runs, and what it returned

Every check below was executed in this repository in the `tcell-campaign` environment. Results
are the ones printed by the commands as written. A check that was not run says so.

---

## 1. The Stage 3 gate

`campaign/gates/stage3_gate.py` decides whether a regulatory-discovery submission advances.

**It computes its verdict and never reads one.** The worker supplies fixed-schema CSVs of raw
per-group values with no verdict column; the gate recomputes PASS/FAIL through
`benchmarks/score3_januszyk.py` using thresholds read from `benchmarks/stage3_thresholds.csv`.

**What decides advancement** (campaign steering, Dec 2026 — Chung et al. is demoted from ground
truth to a wiring check):

| criterion | rule |
|---|---|
| J1 cross-tumour-type reproducibility | called in >50% of sub-tests within ≥50% of ≥3 tumour types |
| J2 cross-donor **and** cross-study reproducibility | the same, over ≥5 donors and ≥2 studies; a single-study submission fails J2 rather than passing silently |
| J3 survival of dropping the defining genes | effect keeps ≥50% of its size with the same sign |
| J4 survival of the study-bias control | observed > null p95, ≥100 permutations |
| J5 stability when the annotation changes | called under ≥2 annotation variants |

A candidate advances only if all five hold, and every advancing candidate must carry a testable
hypothesis with an assay (`NALM6_repeated_antigen` or `BxPC3_organoid`) and a falsifier.

**Non-gating diagnostics**, reported as one line each and unable to fail anything: the Chung
recovery composite (when Chung-format tables are present and the reference is staged) against the
`expression_z` baseline of 0.4869, and the frozen Stage 2 composite.

**Fail-closed conditions.** Missing submission directory; missing required file; missing column;
header with no rows; empty or non-numeric value in a numeric column; two files with the same
required name anywhere under the submission; any CSV carrying a self-declared verdict column;
missing, empty or non-numeric thresholds file; scorer raising. `sys.path` is bootstrapped on the
first lines of the file (PYTHONSAFEPATH keeps the script's directory off `sys.path`), and
`CAMPAIGN_ROOT` overrides the repository root so the suite runs against fixtures without writing
into the repo.

---

## 2. Checks run, with results

| # | command | result |
|---|---|---|
| 1 | `python harness/selftest.py` | **52/52 checks passing**, exit 0 |
| 2 | `python campaign/check_box2_gate.py` | **14/14 checks passed**, exit 0 (99 vocabulary names, 22 canonical keys) |
| 3 | `python campaign/gates/test_stage3_gate.py` | **27/27 cases behaved as specified** (6 clean-pass controls, 21 defect fixtures), exit 0 |
| 3b | `python benchmarks/test_interaction_layers.py` | **4/4 checks passed**, exit 0 (asserts `pseudobulk(genes=)` is subset-invariant) |
| 4 | `python campaign/gates/stage3_gate.py campaign/gates/fixtures/clean_pass` | `passed: true`, 2 of 3 candidates advance (CAND001, CAND002), **exit 0** |
| 5 | `python campaign/gates/stage3_gate.py campaign/gates/fixtures/clean_below_bar` | `passed: false`, 0 advance, problem is the advancement count, **exit 1** |
| 6 | `python harness/cli.py validate --role supervisor --task s2-07a --file supervisor_r1/supervisor_review.json` | `ok: true`, no problems |
| 7 | `python harness/cli.py validate --role supervisor --task s2-07a --file supervisor_r2/supervisor_review.json` | `ok: true`, no problems |
| 8 | `shasum -a 256 -c benchmarks/FROZEN.sha256` | all 5 entries **OK** (`score.py`, `canonical_states.csv`, `canonical_maps.csv`, `canonical_prior.csv`, `baselines.csv`) |
| 9 | `python campaign/exchange/test_resolution_rule.py` | **8/8 checks passed**; all 5 documented resolutions reachable, none undocumented |
| 10 | `python campaign/exchange/run_exchange.py` (the 11 steps it drives) | every step exit 0; artefacts in §8 of `SUPERVISOR_EXCHANGE.md` |
| 11 | the same driver re-run from the raw h5ad into a clean directory | reproduced every published number exactly: 7,076 opposite calls, AUROC 0.0618, 706 cells changed, tumour-type AMI 0.1448 → 0.1050, 535 unresolved |

Not run: `harness/cli.py gate --stage 3` against live campaign state (no campaign is
initialised in this checkout), and `benchmarks/preflight.py`.

---

## 3. The test suite, and why the controls are not optional

`campaign/gates/test_stage3_gate.py` invokes the gate as a **subprocess**, never imports it, and
pairs every defect fixture with clean fixtures that must exit 0. The reason is a failure that has
already shipped here: four gates crashed on import, every invocation exited 1, and nine of
thirteen defect tests "passed" on the crash. A defect-only suite cannot tell *caught it* from
*crashed*.

Each defect case also asserts **why** the gate failed, by substring. A non-zero exit for the
wrong reason is recorded as a failure.

### Clean-pass controls (must exit 0)

| control | what it rules out |
|---|---|
| `clean_pass` exits 0 | the gate is not failing everything |
| `clean_pass` under `PYTHONSAFEPATH=1` | the `sys.path` bootstrap works where the script's directory is not on the path |
| `clean_pass` with an external `CAMPAIGN_ROOT` | thresholds and scorer resolve outside the repo, so fixtures never write into it |
| Chung tables present, reference absent → still exits 0 | the demoted diagnostic cannot fail a submission |
| `clean_below_bar` exits 1 **on the advancement count** | the verdict is computed, not constant: a structurally perfect submission that misses the bar fails for that reason and no other |

### Defect fixtures (must exit 1, for the stated reason)

missing required file · missing required column · empty table (header only) · non-numeric value ·
empty cell in a numeric column · two files with the same required name · self-declared verdict
column · self-declared verdict in a side CSV · thresholds file missing · threshold value
non-numeric · `candidate_id` absent from `regulator_calls.csv` · `group_type` outside the
vocabulary · `n_called` > `n_total` · assay outside the two in vitro systems · empty falsifier ·
duplicate `candidate_id` · submission directory does not exist.

Each is one mutation of `clean_pass`, built in a temporary directory, so a passing defect test
shows the gate caught *that* defect.

### A defect review caught in the exchange's rule engine

`supervisor_resolve.py` ended with an unconditional `return "PRESERVE_UNCERTAINTY"`, while
`commission.json` reserves that outcome for combinations in which T2 passes. A submission whose
candidate could not be separated from cytotoxic effectors once its defining genes were dropped
would have been told to *preserve* an annotation the evidence does not support. It produced no
wrong output in the exercised run, because T0 failed first and short-circuited it. Fixed by
adding the fifth documented resolution, `EVIDENCE_INSUFFICIENT`, and
`campaign/exchange/test_resolution_rule.py` now asserts that every resolution the commission
documents is reachable and that no code path returns one the commission does not document
(8/8, check 9 above).

### A defect the suite caught

On its first run the suite reported 21/22. The failing case was *submission directory does not
exist*: the gate exited 1, but by raising `KeyError` in `main()` rather than through the
fail-closed path, because the early return omitted the `chung_diagnostic` key. The exit code was
right and the behaviour was wrong — precisely what a suite that only checks exit codes would have
passed. Fixed in `evaluate()`; the suite then returned 22/22.

---

## 4. Fixtures

`campaign/gates/fixtures/` holds two clean submissions generated by `make_fixtures.py`
(`clean_pass/`, `clean_below_bar/`). **All values in them are synthetic** and carry no biological
claim; they exist to exercise the gate's arithmetic. The defect fixtures are not stored — they are
derived at test time as single mutations of `clean_pass`.

---

## 5. Where the gate is wired in

`stage3_gate.py` exposes `gate_plugin(campaign, stage, accepted)` in the shape
`harness/cli.py gate` expects, so it can be called from `campaign/hooks.py` alongside the Stage 2
score audit. That wiring is **not** added to `hooks.py` in this change: `hooks.py` is a frozen
campaign input and editing it is the orchestrator's call, not this task's.
