# Blockers against the brief's acceptance test

Audited 2026-12-03 against `campaign/brief.md` Part 1 Q7:

> A worker identifies an effector-like exhausted population that reproduces in held-out tumour
> studies and is distinguishable from conventional effectors and terminally exhausted cells, and
> nominates a plausible chromatin or signalling partner. Can the population advance to regulatory
> discovery, and the partner advance as an experimental hypothesis, even if agreement with another
> paper's labels does not improve and no TEXterm–TRM comparison was performed? **The answer must
> be yes.**

Status of each component against that scenario. "Blocks" means the scenario would be rejected,
scored zero, or forced down a path the brief allows it to avoid.

## Clear — does not block

| component | why it is fine |
|---|---|
| `benchmarks/score3_januszyk.py` | **Zero TEXterm dependencies**; criteria are cross-study recurrence, separation from nearest alternatives, single-driver checks, study-bias independence, annotation stability. Chung appears only as a non-gating diagnostic. |
| `benchmarks/score.py` (Stage 2, frozen) | Reports a diagnostic composite. Under the Dec-3 amendment it no longer gates advancement, so disagreeing with author labels costs nothing. Frozen and unchanged — all five `FROZEN.sha256` entries verified. |
| `campaign/hooks.py` Box 2 gate | Requires a marker-level definition for an invented state name. An effector-like exhausted population supplies one; this constrains bookkeeping, not biology. |
| `benchmarks/STAGE2B_OPEN_ANNOTATION.md` | Already allows novel subsets, merged labels and continuous scores, with the frozen score computed from mapped labels. |
| `campaign/exchange/*` | Contrast-agnostic. The split-versus-continuum machinery takes any two assignments of any population. |
| `reference/baxter_epi_reference.csv` | A chromatin partner can be nominated and evaluated without any TEXterm/TRM contrast. |

## Verified by running the acceptance test, not by inspection

Two fixtures under `campaign/gates/fixtures/` encode Trenton's scenario and are run by the gate:

| fixture | what it encodes | gate result |
|---|---|---|
| `acceptance_pass_no_chung` | replicated effector-like exhausted population; **no Chung-format tables, no TEXterm–TRM comparison**; partner plausible but weakly evidenced (`population_confidence=high`, `mechanism_confidence=low`) | **passed: true, 1 candidate advances, exit 0**; Chung diagnostic `not run: the submission has no Chung-format TF tables` |
| `acceptance_fail_no_replication` | the identical case with **held-out recurrence broken** | **passed: false, 0 advance, exit 1**, naming the five criteria |

So the answer to the brief's Q7 acceptance test is **yes**: the population advances, the Chung
calibration is recorded as inapplicable rather than failed, and the partner is exported with its
two confidences separate. The paired fail case shows that a genuinely inapplicable calibration and
missing evidence for a required criterion produce **different outcomes** — the first is skipped,
the second stops the submission.

## Fixed in this PR

**B1 / B2 — "not applicable" now exists.** `score3_januszyk.py` gained `NA`, `NA_ELIGIBLE`,
`NA_FORBIDDEN` and `resolve_na()`. A criterion that cannot be formed is excluded from the
advancement decision; a criterion in `NA_FORBIDDEN` (the five Januszyk-internal ones) **raises** if
marked NA, so absent evidence can never be laundered into an exemption.

**B3 — withdrawn, my audit was wrong.** I reported that `stage3_gate.py` "still imports the Chung
scorer" from a plain grep. It imports `score3` only *inside* `chung_diagnostic()`, which is
documented non-gating, and the gating path uses `score3_januszyk` alone. The pass fixture confirms
it: a submission with no Chung tables passes. No change was needed.

**B6 — confidences separated.** `hypotheses.csv` now requires `population_confidence` and
`mechanism_confidence` alongside `subset`, `direction`, both predicted readouts, `assay` and
`falsifier`. `direction` is validated against `{KO, OE}` and may be empty where evidence supports
no direction.

**B11 (new, found while testing) — the thresholds file was missing from the repo.**
`load_thresholds()` refuses to invent a bar, so the gate could not run at all.
`benchmarks/stage3_thresholds.csv` is now committed, with a `rationale` column justifying each of
the eight values.

**B4 — the three Stage 3 cards were rewritten (2026-12-03).** Each now opens by requiring the
worker to **choose a comparison and justify the comparator** among the annotated T cell
populations, with effector-like exhausted versus conventional cytotoxic effectors given as a
worked example rather than a required axis. `s3-07_perturbseq_shortlist.md` was renamed
`s3-07_lab_shortlist.md` (id `s3-07` unchanged) and rewritten for the assays that exist — NALM-6
repeated-antigen and BxPC-3 organoid co-culture, read out by flow, 10x Flex, Perturb-seq or cell
counts — stating that a purely transcriptional prediction is fully testable. `s3-03_tf_networks.md`
additionally carries the new non-optional method-extension assignment (see B12). The Chung
TEXterm-TRM comparison survives on all three as explicitly optional calibration, with reshaping a
comparison to unlock it disallowed. All 27 cards parse, no duplicate ids.

**B5 — `benchmarks/STAGE3_PREREG.md` was restructured (2026-12-03).** Section 5 is now split:
**5a** advancement criteria J1-J5, Januszyk-internal, scored by `score3_januszyk.py`, all in
`NA_FORBIDDEN`; **5b** the Chung C1/C3 calibration, optional and non-gating, NOT APPLICABLE wherever
the comparison lacks a TEXterm/TRM-like pair; **5c** method criteria C2, C6, C7 and the new C8 that
apply to every submission. Section 1 states that the analyst chooses the comparison. Section 6
demotes Chung-novelty from an entry condition to an annotation on the output. Section 10 was
rewritten from "reduced state sets are expected, not a failure" to "the atlas's own state set is
the substrate, not a degraded one" — the absence of an externally defined state carries no penalty.

**B12 (new) — the method-extension assignment was missing.** The brief required a four-layer
interaction map, which a worker could satisfy by scoring regulons and overlaying known protein
interactions, never reaching the question of whether the added layer *helps*. Card `s3-03` and
prereg criterion **C8** now require: state what the extension predicts before running it, compare
against a simple baseline on the same data, ablate the added layer, and report whether it
**helped, hurt, or made no measurable difference** to candidate ranking on independent evidence.
A credible negative is a full result; the measured precedent that removing `tf_target` *raised* the
reference hit rate from 0.059 to 0.084 is cited on the card so the risk is concrete.

## Still open

**B7 — CD4 is reachable but not exercised.** The brief now requires a documented, split-aware CD4
selection and `AGENTS.md` carries it; no CD4 run has been performed. 274,897 CD4-lineage
development cells are reachable; the ProjecTILs human CD4 TIL map remains unusable as a reference
(built from Zheng 2021, would leak into the Zheng validation split).

## Also found, unrelated to the acceptance test

**B8. `AGENTS.md` documented the wrong split join key — fixed 2026-12-03.**
It said join `januszyk_split_v1.csv` on `study`. The file has 206 rows over 190 studies; ten
studies span several cancers and **four are split between the two validation categories**
(GSE123813, GSE125449, GSE151530, GSE189903 are each `validation_study` for one cancer and
`validation_cancer` for another). A study-only join duplicates rows (206 -> 270 on the split file)
and makes the validation category ambiguous.

**Correction to an earlier version of this entry:** it claimed a study-only join could move a
validation cell into development. That is **not supported** — measured, **0 studies span
development and validation**. The claim is withdrawn. The real defect is row duplication and an
ambiguous validation category, which still corrupts per-split counts and held-out-cancer analyses.
Now documented as `(study, cancer)` with a post-merge check on row count, unique cell ids and
development/validation overlap.

**B9. An all-cell k=15 kNN graph fragments** into 7,404 components with 111,168 cells in
micro-clusters, 97.8% from GSE167036. The authors' sketch step suppresses this; a worker skipping
the sketch will hit it.

**B10. ~8,200 development cells carrying γδ TCR transcript** sit inside the CD8 selection labelled
as αβ CD8 states, and the NK label carries more TRDC per cell than any CD8 label. An inclusion
error, not an exclusion one.
