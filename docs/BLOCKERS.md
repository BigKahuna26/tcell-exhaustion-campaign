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

**B14-B16 (2026-12-03) — three workflow issues raised from a separate campaign, checked against
the harness before changing anything.** Most were already handled; the audit is recorded here so
nobody re-opens them.

*Already handled, no change made:* the recoverable backlog exists — `triage.md`'s
`release_to_stage` lets a sound follow-up wait for the stage that needs it "without holding the
current gate". Stopped-is-not-refuted is enforced twice in `rules.py`: `decision REFUTED needs at
least one failed check` (a quota stop has no failed check) and `blocked is true but
verdict.evaluable is true` ("could not run, yet evaluated"). An ACCEPT could already carry
`unsupported_claims` with instructions for restating them.

**B14 — follow-up priority was never written down.** Triage's only test was "changes the next
stage's decisions", which does not capture a follow-up that would *invalidate* downstream work.
`triage.md` now carries the override: a split-assignment error, a lineage-selection error, a
development/validation leak, or a label that does not mean what downstream work assumed runs
IMMEDIATELY in the current stage, because everything built on them inherits the defect. Optional
reproduction refinements go to the backlog, with the instruction to protect time for the
worker-supervisor discovery loop. Inside discovery the test changes: prefer the follow-up that
**distinguishes competing explanations** (does the subset survive removal of the dominant study?)
over one that adds precision to the favoured one.

**B15 — a verified computation was discarded to fix a sentence.** A denominator or wording error
that a verdict *rested on* forced a full REVISE and a full re-run. Reviews now carry
`revision_scope`: **`CLAIMS_ONLY`** preserves the tables and scripts and rewrites the claims
against those existing outputs, with the worker forbidden to recompute; **`REANALYSIS`** reopens
the computation. The test between them is whether the corrected version still says the same thing
about the biology. `supervisor.md` also now requires that an accepted correction **reach the
exported artefacts** — a number fixed only in the narrative while the old value stands in the
exported map or shortlist is not corrected, it is inconsistent. Enforced in `rules.py` (REVISE
without a scope, and ACCEPT carrying one, are both rejected) with three new selftest checks.

**B16 — the scorer counted rows, not unique groups. This was a live bug, not a documentation
gap.** `group_stat` computed `n = len(rows)` over `reproducibility.csv`, so the same patient
contributing through two studies counted as two donors: rows carrying donor ids P1, P1, P2, P3, P4
is four patients and **cleared the five-donor bar**. Multiple labels, contrasts or reference
datasets drawn from the same patients are sensitivity checks, not independent replication. The
scorer now counts distinct identifiers and raises on a repeated `(candidate, group_type, group)`,
because two rows for one patient make `n_called` ambiguous as well as inflating the count. Each
candidate also gets a reported `evidence_independence` census — cells, samples, donors, studies,
cancer types — in which **an unavailable identifier is reported as `None`, never as 0 or 1**, and
any units the submission declares as drawn from the same patients are named. Regression fixture
"DEFECT same donor counted twice as independent replication" added; the gate suite is now 23/23
and the harness selftest 52/52.

**B7 — CLOSED (2026-12-03). The CD4 selection was exercised on real staged data.**
`docs/CD4_SELECTION.md`, with `benchmarks/cd4_coverage.csv` and `benchmarks/cd4_smoke_test.json`.
No subsampling, no deviations. The packaged `split` column was dropped and re-derived by join so
the join was tested rather than assumed: 387,939 CD4 cells in, 387,939 out, `validate="many_to_one"`
passed, 0 null splits, cell ids unique, max 1 split per cell, and 387,939/387,939 agreement with the
packaged column. The study-only hazard reproduced — joining on `study` alone inflates the CD4
selection to 426,725 rows (+38,786). CD4 by split: development **274,897**, validation_study 87,022,
validation_cancer 26,020; every prior audit figure reconciled exactly, none disputed. The full
274,897-cell development subset loads in 27.1 s at 4.0 GB peak, 19,921/19,923 genes detected, median
3,206 counts and 1,284 genes per cell.

Four findings worth carrying forward, none of which were assumed:
- **`Lym T CD4+/IL7R+` is not an IL7R-defined population.** FOXP3 enriches 14.9x/9.8x in Treg and
  CXCL13 12.9x/10.5x in Tfh, but IL7R only **1.40x/1.32x**. Read that label as the residual
  non-Treg, non-Tfh CD4 compartment. (The sub-agent asserted uniform marker coherence first and
  corrected itself on measurement.)
- **CD4 transcript is detected in only 27.3% of CD4-lineage cells**, and CD8A in 14.3% of them.
  Per-cell marker gating is not a valid substitute for the cluster-level label; a naive purity
  check will report alarming and expected "contamination".
- **There is no staged, human, Zheng-free CD4 reference map.** ProjecTILs' human CD4 map is built
  from GSE156728, whose BCL/ESCA/MM/PACA cells are the scored validation set, so the leak is
  donor-level. Three options remain: the atlas's own development labels as an internal reference
  (zero new staging, three states only), `ref_TILAtlas_mouse_v1` cross-species (5,374 CD4 cells),
  or literature signature scoring with no map.
- **A CD4 exhaustion axis built on CXCL13 is confounded** with the CD8 readout the campaign already
  scores, since CXCL13 defines both `Lym Tfh CXCL13+` and CD8 Tex. The CD4 arm needs its own state
  definition before claiming an exhaustion result.

**B13 (found by B7, fixed) — the γδ rule was quoted without its definition.** The brief cited
"~8,200 cells" while the rule `TRDC >= 2 & TRGC1 + TRGC2 >= 1` lived only in `RECONSTRUCTION.md`,
so the figure could not be reconciled against any other measurement. A permissive rule on the CD4
selection flags 10.62%; among the cells it flags, 90.9% also carry TRAC or TRBC, which is
transcript co-detection and not a false-positive rate (that would need independently established
cell identities and a different denominator). Lineage identity is unresolved by this check. The brief now carries the rule
beside the number and both figures, labelled as non-comparable.

## The card-to-export run, and what it found (2026-12-03)

One worker was handed card `s3-03` and run end to end on real data. `docs/WORKER_CASE.md` is the
cycle; `docs/CARD_FEEDBACK.md` is the worker's own list of 9 card defects, 2 of them blockers. This
was the point of the exercise — none of these were visible from reading the cards.

**B17 — BLOCKER, FIXED. The cards required an empty `direction`; the scorer rejected it.**
`s3-07` rule 2, prereg C7 and `s3-03` all say to leave `direction` empty where the evidence supports
no direction, calling an unjustified direction "worse than none". `DIRECTIONS = ("KO", "OE")` did
not contain `""`, so a card-compliant submission raised **before a single criterion was scored**:
scorer exit 1, gate exit 1, no per-criterion output. The same submission with a fabricated
`direction="KO"` scored exit 0 and advanced 3/3. **The gate rewarded exactly the epistemic error it
was written to prevent**, and the message named the schema rather than the contradiction, so a
worker on the day would most likely have "fixed" it by inventing a direction. Blocker B6 claimed
this already worked; it never did. `DIRECTIONS` now includes `""`, with both a pass fixture
(empty direction accepted) and a defect fixture (bogus direction rejected) — neither existed, which
is why 22/22 passed before and after.

**B18 — BLOCKER, FIXED. `reference/interactions_human.csv` existed nowhere.** Card `s3-03` requires
evidence-labelled edges and `load_interactions()` defaulted to that path; the file was in neither
the repo nor the data root, and `build_interactions.py` could not regenerate it because the five raw
OmniPath dumps were not staged either. The worker recovered by fetching from omnipathdb.org live —
**a network dependency on a card that otherwise runs offline, and impossible behind a blocked
allowlist on Dec 7**. The rebuilt table (514,290 edges, 15 evidence types, retrieved 2026-12-03) and
`protein_study_bias.csv` (needed by `study_bias_report`, derived from the same missing file) are now
staged at `$TCELL_DATA/reference/`. `load_interactions()` also no longer takes a bare relative path:
`resolve_reference()` tries `$TCELL_DATA`, `$CAMPAIGN_REPO`, the repo root and the CWD, and raises
naming every location tried.

**B19 — SERIOUS, FIXED. `pseudobulk(genes=...)` renormalised against the gene list passed.** The
matrix was subset **before** the CP10K library size was summed, so a focused panel silently
renormalised every value against that panel. Measured on identical cells, a 36-gene list vs the
full 11,247-gene universe: TOX +0.484 vs +1.999, BATF +0.218 vs +2.014, and **STAT3 reversed sign**,
−0.879 vs +1.783. The worker's first pass at both robustness controls used a short list and both
appeared to **refute** the population (retention 0.08–0.25); on the full universe the same controls
retain 0.79–0.96. This is the worst class of defect — it produces plausible numbers, and a collapse
under a control reads as an honest negative, which is what this campaign rewards, so nothing flags
it. `genes=` is now a column selection only; the denominator is always the full library.
`benchmarks/test_interaction_layers.py` asserts subset-invariance exactly. Writing that test also
surfaced an unrelated crash — every group below `min_cells` raised "need at least one array to
concatenate" — now an empty frame with the right columns.

**B20 — FIXED. The NOT APPLICABLE machinery was dead code.** `NA_FORBIDDEN` listed
`cross_study_recurrence`, `separation_from_alternatives`, `no_single_driver`,
`study_bias_independence`, `annotation_stability` — names that appear nowhere else — while the
scorer emits `J1_cross_tumour_type` … `J5_annotation_stability`, and `resolve_na()` was **never
called**. A worker trying to mark a criterion NOT APPLICABLE would have found nothing to mark, and
the mechanism the preregistration describes at length did nothing. Names aligned, `resolve_na()`
wired into the advancement path, and missing evidence now raises rather than passing silently.

**B21 — FIXED. The two confidences were never validated.** `s3-07` rule 4 says population and
mechanism confidence "must not be collapsed"; the scorer checked `falsifier`, both readouts and
`partner_or_pathway` for emptiness but neither confidence, so both could be blank and pass.

**B22 — FIXED in the cards, by specifying what was left to taste.** The worker showed that
`reproducibility.csv` never defined what `n_called`/`n_total` count, so two agents would produce
incomparable J-scores; that `study_bias_control.csv` is named for a permutation that **cannot work
on a paired design** (permuting study labels leaves every paired delta untouched); that J3 is a
trivial pass for a per-gene statistic (retention ~1.000 means nothing); that `expression_z` is
**not computable on a two-population comparison** (z-scoring two states gives ±1 for every gene,
and its 0.487 composite is defined on Chung criteria that are NOT APPLICABLE there); that the γδ
rule was not on the card (the permissive reading flags 37.8% of cells, 16× the documented figure);
and that the 30.6% expressed-edge bound is irreproducible without naming its panel. Prereg section
5a-bis now defines every unit; card `s3-03` carries the γδ rule, the two-population baseline
substitution, and the panel behind the number.

**B23 — DOCUMENTED, not a defect. The card's verdict and the gate measure different things.** The
worker's network **failed** its shuffled-edge null (real 6.9% vs null 10.5%) while 3 of 3
candidates advanced with every J criterion passing. These are different questions — the gate asks
whether a candidate regulator is reproducible, the card asks whether the network drawn around it is
interpretable — and a candidate can be solidly reproducible inside a network that is noise. Card
`s3-03` now says so explicitly and instructs that the gate's exit code never stand in for the
card's verdict.

### What the run also confirmed

The biology survived every control: AMI with the published CD8 label (0.100) **exceeded** AMI with
sample (0.095), study (0.072) and cancer (0.065) — inverting the earlier supervisor precedent where
donor and tumour type dominated. Effects retained 0.79–0.91 under depth and cell-cycle matching and
0.95–0.96 without the dominant study. Two independent structural findings: **TOX and BATF have zero
curated OmniPath edges onto the 30-gene receptor panel**, and PRDM1 has exactly one (TGFBR2, one
source, zero PMIDs, no differential signal) — the same blindness the prereg documents for chromatin
regulators, now shown for the canonical exhaustion TFs. The method extension returned a **credible
negative** (no measurable difference, p = 0.135 against a rewired-edge null), reported with the
caveat that the baseline itself has no signal against the Baxter screen.

## Verdict-integrity audit (2026-12-03)

Prompted by another campaign whose verdict parser read "ACCEPT? No -- see below" and an ACCEPT
later corrected to REVISE as approvals; one affected task contributed 16 knowledge-base entries.
Traced through our real workflow -- supervisor submission, task status, curation, knowledge base --
and exercised as `harness/test_verdict_integrity.py` (18 checks).

**We never had the parser defect.** `decision` is a schema enum (`ACCEPT` / `REVISE`), it is the
only thing `_after_supervisor` branches on, and nothing anywhere scans rationale text for verdict
keywords. The test asserts this with reviews whose `notes` literally contain "considered ACCEPT,
see below; also considered REVISE", because a review may legitimately discuss a rejected
alternative and keyword scanning cannot tell that from a verdict. Five malformed spellings
(including the exact string from the incident) are refused, the task stays `in_review`, the
worker's artifacts are preserved for a clarified resubmission, and nothing reaches the knowledge
base.

**We DID have the second half, and it was worse than a parse error.** An ACCEPT was
**unretractable**. The moment it landed the supervisor's claim was released, so a supervisor who
noticed their own error got `s1 does not hold the supervisor claim on t1` -- a message about
claims that says nothing about verdicts -- while curation proceeded and published the finding
anyway. Measured before the fix: `kb=1, state=accepted` with the correction refused. A reviewer
who caught their own mistake had no way to stop it.

`Campaign.retract_review()` now lets the accepting supervisor correct the verdict while the
acceptance is still pending (`awaiting_curation` / `awaiting_validation` / `awaiting_novelty` /
`awaiting_edit`), exposed as `python harness/cli.py retract`. Only that agent may retract, the
payload must be a well-formed REVISE, the retraction is recorded in
`review.r<N>.retracted.json` rather than silently replacing the review, and the worker's artifacts
are untouched. Once a task is `accepted` the findings are published and retraction is refused
with a message saying the withdrawal is a re-review -- a silent un-publish would leave downstream
work resting on entries that no longer exist.

**Nothing to remediate.** Checked for curated output: `knowledge_base/`, `results/` and
`discovery/` hold only their README placeholders, no campaign state exists outside my own
`/tmp` init smoke-tests, and every `knowledge.json` found has **0 entries**. The campaign has
never been run for real, so no finding was ever published under the defect.

**Triage authority (same report, second issue).** The other harness repeatedly handed workers
campaign-wide decisions they had no authority to make. `harness/roles/triage.md` now separates
three routes: a question the frozen brief already settles is REJECTED citing the clause; a
genuinely unresolved question of *scope* is REJECTED and routed to the campaign owner, never
released to a worker; a *scientific* disagreement is RELEASED as a discriminating analysis naming
the outcome that would favour each side. The test between the last two is whether evidence from
this atlas could settle it. Duplicate proposals are now consolidated into one released task
carrying the union of what they asked, with the others rejected by name, rather than the second
and third being dropped and their additions lost.

## Interrupt/resume, gate provenance and discovery capacity (2026-12-03)

Prompted by a correction from the other campaign: the task previously described as falsely
accepted was a **legitimate acceptance followed by a duplicate run after an interruption**. That
is a different defect from a misparsed verdict, and we had it.

**B24 — FIXED. An interrupted curation published the same finding twice.** `_after_curator` writes
the knowledge base *before* `submit` writes `status.json`. A process dying in that window leaves
the task `in_curation` with its entries already published; the curator resumes, retries the
submission it believes did not complete, and the claim is published again. Measured before the
fix: **kb=2 for one finding**, afterwards indistinguishable from two independent findings and read
as corroboration by every later agent — exactly how a duplicate run turns into apparent
replication. `_kb_add` is now idempotent per `(branch, task, attempt, claim)` via a stable
`entry_id`, and a suppressed replay is logged as `kb_duplicate_suppressed` rather than passing
silently. Ordinary double-curation was already blocked (a second curator cannot claim an accepted
task); the crash window was not.

Each entry now carries the **producing attempt** (`revision`) and the sha256 of that attempt's
result file, so an accepted attempt stays identifiable after the fact. A later attempt **appends**
and marks the earlier identical claim `superseded_by` — kept, never deleted. `superseded_claims()`
lists each corrected claim with `consumed_by`: the tasks whose packet was issued while the old
entry was live, i.e. the reports that may cite the superseded version. `packet()` records
`kb_seen` per task to make that answerable rather than reconstructed by hand.

Covered by `harness/test_verdict_integrity.py`, now 27 checks (was 18): interrupted-then-resumed
curation publishes exactly once, three replays of one attempt publish one entry, a later attempt
cannot overwrite, and the superseded entry keeps its own evidence and revision.

**B25 — FIXED. Optional follow-ups could stall the stage they came from.** `gate()` blocked on
*any* in-flight task of the stage, so a queue of optional reproduction refinements kept Stage 1
open while the discovery they existed to enable never started — the other campaign's 35 queued
follow-ups behind an already-passed Stage 1, with 111 of 160 slots allocated. Triage now marks a
release `blocking: true` only for work that could **invalidate** a downstream result; everything
else is backlog, still runnable and recoverable, reported in the gate record as
`backlog_not_blocking` so it stays visible. `harness/test_gate_backlog.py` (7 checks) proves Stage
1 passes and Stage 2 opens with an optional refinement still queued, while an invalidating
follow-up does hold the gate. `docs/RUNBOOK.md` reserves 20 of the 60 follow-up releases for Stage
3 and the final block of the day for one complete cycle.

**B26 — ADDED. The gate did not record what it read.** `score3_januszyk.py` now emits a
`provenance` block — every input file with its sha256, byte size and row count — plus the margin
from every criterion to its frozen bar, and a `near_threshold` list. **No threshold moved.**
Results on the real smoke-test submission are in `docs/GATE_PROVENANCE.md`:

- The **card-compliant** submission (empty `direction`) now scores exit 0, 3/3 advancing. This is
  the submission that raised `ScoringError` before B17, so that fix is validated on the real file
  rather than only on fixtures.
- `near_threshold` is empty; nothing sits within 25% of its bar.
- **The submission declares no `split` column**, so the gate cannot confirm which split produced
  it. The prose says development-only and the counts agree, but from the gate's side that is an
  unverified assertion. Recorded, not asserted away.
- J3 passes at retained fraction 1.005-1.009 and is now flagged `uninformative_if_per_gene`:
  removing other genes cannot move a per-gene statistic, so a trivial 1.0 must not read as strong
  evidence.
- **Sensitivity:** J4 would need the effect to retain below **~20.4%** to fail. Measured retention
  is 79-96% under depth and cell-cycle matching and dominant-study removal, so no confound the
  submission tested flips the decision either way. **But the worker's first pass at those same
  controls returned 0.08-0.25 — below the flip point.** Those numbers came from defect B19
  (`pseudobulk` renormalising against the gene list passed to it). Had they stood, J4 would have
  failed and the candidate would have been rejected: a false negative from an infrastructure bug,
  reported as an honest biological negative. The margin analysis cannot catch that; only fixing
  the normalisation did.

## Per-contrast coverage and the post-stage scheduler (2026-12-04)

**B27 — MEASURED, and it changes how a result must be reported.** Checked whether the data support
the comparisons before any score is interpreted (`docs/CONTRAST_COVERAGE.md`,
`benchmarks/contrast_coverage.py`, development split only; validation and sealed labels untouched;
eligibility rules frozen in the script before the numbers existed). An effector-like exhausted
candidate separates from **conventional cytotoxic effectors** at a median paired effect of **5.93**
with **100%** of 101 paired samples agreeing in sign, but from **terminally exhausted** cells at
only **0.42**, with **85%** agreeing across 140 paired samples — **~14× smaller**. Neither contrast
is coverage-limited (39 and 49 studies, 18 and 20 cancers, both far above the frozen bars), so the
unresolved claim is "distinct from terminal exhaustion", and it is unresolved on **effect**, not on
coverage: more cells cannot fix it. A pooled score would have been dominated by the easy contrast
and reported a confidently separated population. Card `s3-03` now requires both contrasts reported
separately with the weak one as prominent as the strong one.

Stated honestly: both separations are **partly definitional**, since the populations were cut on
quantiles of the modules used as separation axes. That is what J3 exists to catch, and it makes the
comparison *between* the two contrasts the informative part — even with circularity in its favour,
the terminal contrast returns 0.42.

**B28 — FIXED. Deferred backlog outranked newly-opened discovery work.** `claim_next` sorted by
`(stage, depth, created_at)`, so a Stage 1 backlog task was handed out **before** Stage 2 work the
moment Stage 2 opened — the optional refinements a campaign deliberately set aside being served
ahead of the discovery their deferral was meant to protect. Sort key now puts non-backlog work
first. Backlog remains fully available, just offered after current-stage work.

Also verified on the post-stage scheduler, now in `harness/test_gate_backlog.py` (15 checks): after
Stage 1 passes with an optional follow-up still pending, Stage 2 work is claimable; the deferred
follow-up stays `queued` and claimable (`claim_next` skips later stages, never earlier ones, so it
is not orphaned); a proposal arriving after closure does **not** re-close the stage (`open_stage`
only advances); and a supervisor can still commission a conclusion-changing follow-up afterwards,
which blocks its own stage without reopening Stage 1 for Stage 2 work.

## Still open

Nothing blocking. B4, B5, B7 closed and B17-B23 resolved on 2026-12-03; see above.

Carried as known limits, not blockers: J3 is uninformative for a per-gene statistic (labelled as such in the report rather than silently passed); the γδ rule reproduces to +5.6% (8,689 vs the documented 8,231) and the gap is unexplained; donor identity is not resolvable across studies in Januszyk, so `sample` is a declared proxy and every donor count is an upper bound.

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
