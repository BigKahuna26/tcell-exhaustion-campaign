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

## Blocks — must be fixed before launch

**B1. `benchmarks/score3.py` cannot express "not applicable".**
`TEXTERM_STATES = {"tex_term", "tex"}` and criteria C1/C3 are defined on Chung's TEXterm and TRM
lists. A submission with no such contrast scores **0**, not `NOT APPLICABLE`, and a zero is
indistinguishable from a failed test. The brief requires NA.
*Fix:* add an explicit `not_applicable` status, excluded from the composite rather than counted as
zero, and have the gate treat NA criteria as absent.

**B2. `benchmarks/score3_januszyk.py` has no `not_applicable` concept either.**
Verified absent from the source. Without it, a criterion that genuinely cannot be formed on a
chosen comparison is scored rather than skipped.
*Fix:* same mechanism, applied at the criterion level, with the reason recorded.

**B3. `campaign/gates/stage3_gate.py` still imports the Chung scorer.**
It imports both `score3` and `score3_januszyk`. Any gating read of `score3` reintroduces the
TEXterm requirement through the back door.
*Fix:* gate strictly on `score3_januszyk`; compute the Chung composite for the report only, with a
test fixture proving a Chung-null submission still passes.

**B4. Three Stage 3 cards are written around the TEXterm/TRM axis.**
- `s3-02_state_selective_tfs.md` — criteria C1, C2, C3, all Chung-contrast.
- `s3-03_tf_networks.md` — framed as the "protective-versus-dysfunctional contrast", naming
  TEXterm and TRM as the minimum contexts.
- `s3-07_perturbseq_shortlist.md` — criterion C7, and the filename still says perturbseq.
*Fix:* rewrite each to take the comparison as a parameter with a stated biological reason, and
rename s3-07 away from Perturb-seq, which is not one of Trenton's assays.

**B5. `benchmarks/STAGE3_PREREG.md` is still organised around TEXterm-versus-TRM.**
Sections 5 and 11 define C1/C3 on that contrast and section 10 treats a missing TEX/TRM pair as a
reduced state set rather than as a normal choice of comparison.
*Fix:* restate C1/C3 as the optional Chung calibration and promote the Januszyk-internal criteria
to primary.

**B6. Nothing tracks population confidence separately from mechanism confidence.**
`hypotheses.csv` carries one evidence ranking.
*Fix:* two required columns — population confidence and mechanism confidence — that cannot be
collapsed into a single score.

**B7. CD4 is out of scope in the built pipeline.**
The brief puts all T cells in scope. The built pipeline is CD8-only, by an explicit decision on
2026-12-03 when Trenton said his in vitro models are CD8. The excluded compartment is measured:
**274,897 CD4-lineage development cells** of 629,430 T-labelled, plus 6,505,793 atlas cells
(50.6%) with no fine label and no staged expression.
*Status:* a documented scope reduction, not a defect — but the brief and the pipeline disagree
until CD4 is either staged or the brief says CD8-first explicitly. The ProjecTILs human CD4 TIL
map cannot be used as a reference: it is built from Zheng 2021 and would leak into the Zheng
validation split.

## Also found, unrelated to the acceptance test

**B8. `AGENTS.md` documented the wrong split join key — fixed 2026-12-03.**
It said join `januszyk_split_v1.csv` on `study`. The file has 206 rows over 190 studies; ten
studies span several cancers and **four carry different splits per cancer** (GSE123813, GSE125449,
GSE151530, GSE189903 are each `validation_study` for one cancer and `validation_cancer` for
another). A study-only join duplicates rows and can **move a validation cell into development**.
Now documented as `(study, cancer)` with a post-merge check.

**B9. An all-cell k=15 kNN graph fragments** into 7,404 components with 111,168 cells in
micro-clusters, 97.8% from GSE167036. The authors' sketch step suppresses this; a worker skipping
the sketch will hit it.

**B10. ~8,200 development cells carrying γδ TCR transcript** sit inside the CD8 selection labelled
as αβ CD8 states, and the NK label carries more TRDC per cell than any CD8 label. An inclusion
error, not an exclusion one.
