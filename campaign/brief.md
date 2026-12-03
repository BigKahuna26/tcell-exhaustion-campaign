# Research brief — tcell-exhaustion-v1
## Reconstructing and improving T cell annotation in a pan-cancer atlas, and using it to find regulatory programs

> **Status: FROZEN for launch, 2026-12-03.** Part 1 was revised to Trenton's written
> specification and carries two final corrections from his review: Part 1 now states the same rule
> as Part 2 about failed subsets (a graded score is retained only when the continuous signal
> independently replicates), and the γδ co-detection figure is described as co-detection rather
> than a false-positive rate. Part 1 is the scientist's answers; Part 2 is what agents act on.
> Calibration numbers carried over from the original benchmarks are identified as such at the
> point of use. `harness/cli.py init` stamps this file's sha256 into the campaign state as
> `brief_sha256`; editing it after init invalidates the campaign.
> Anchors: Januszyk et al. 2026 (*Conservation of the tumour microenvironment across organs and
> species*) — the data; Yoon et al. — the autonomous-campaign precedent; Chung et al. 2026 and
> Taiji — a methodological starting point, not a target; Masopust et al. 2026 — the naming
> standard. See `docs/references.md`.

# PART 1 — the scientist's answers

**1. What are we asking, and what would we do differently depending on the answer?**
Can we reconstruct and improve the annotation of **all T cells in the Januszyk tumour atlas**, and
then use those annotations to discover which regulatory programs and protein partners distinguish
biologically relevant T cell populations?

CD4 and CD8 are both in scope, and workers may identify further T cell subsets. The **first deep
analysis** is CD8 exhaustion — progenitor-exhausted, effector-like exhausted and terminally
exhausted. Those are starting hypotheses, not a required partition: workers may split or merge
populations, name states the atlas does not, or conclude that a continuous transition describes
some cells better.

There is no single organizing comparison. **Terminal exhaustion versus tissue-resident memory is
not the axis of this campaign.** Every annotated T cell population in the atlas is eligible as a
comparator, and each contrast must be chosen for a stated biological reason. For an effector-like
exhausted candidate the informative comparisons are against conventional cytotoxic effectors — to
test whether the candidate is only capturing cytotoxicity — and against progenitor- and terminally
exhausted cells, to establish what distinguishes it *within* exhaustion. Residency is examined
where it is informative, and **a residency program may overlap an exhaustion state**; they are not
exclusive. No worker is required to run every pairwise comparison.

What we do differently: a population that survives its own replication and separation tests
advances to regulatory discovery, and its nominated partners become experimental hypotheses for
the NALM-6 repeated-antigen or BxPC-3 organoid co-culture. If a discrete subset fails to
replicate, **retain a graded score only when the continuous signal independently replicates; if
neither replicates, reject the proposed refinement.** A graded score is a positive finding about a
continuum, not a consolation prize for a failed split (Part 2 states the same rule). **Failing to
improve on an external benchmark does not by itself commit the lab to anything** — it is one
diagnostic among several.

**2. What would we have to see to believe it?**
A refinement is kept on evidence about the data, not on agreement with anyone's labels:
- it is **defined on development studies, the definition is frozen, and it recurs in untouched
  studies** without being redefined;
- it is separable from its **nearest biological alternatives on both sides**, using evidence
  beyond the genes that defined it;
- technical confounders are excluded, and **no single donor or study carries the result**;
- a discrete subset describes the data better than a continuous transition — and where both
  explanations fit, that uncertainty is **preserved**. "We cannot distinguish these; here is the
  graded score" is a valid accepted outcome.

**The replication standard matches the claim.** A pan-cancer claim needs cross-cancer support. A
cancer-specific claim is tested in independent cohorts of that cancer, and is not penalised for
failing to generalise beyond it.

**Confidence in a population and confidence in a proposed mechanism are tracked separately.** A
well-replicated population may carry a speculative partner, and that combination is reportable as
long as the two confidences are not merged.

**3. What would make us throw a result away?**
Cells treated as replicates; one study or donor carrying the effect; circularity, where the genes
that defined a group are then used to test it; depth, mitochondrial or sorting confounds;
validation data touched during development; a "novel" state that is a known state under a new
name; mechanism asserted from transcripts alone; a state name used without a marker-level
definition (Masopust Box 2, enforced in `campaign/hooks.py`); a numeric claim with no command in
`commands_run`; and a perturbation direction asserted where the evidence does not support one —
**direction is optional and must be earned**.

**4. What do we already know is in there?** (positive controls) — see Part 2, Controls. For the
chromatin layer the pre-registered **method** control is PBAF: ARID2, PBRM1 and BRD7 are the top
chronic-selective hits in the Baxter screen and must return as one complex. Chung's TF tables are
a **wiring check only**. Neither is a discovery target and neither gates anything.

Stage 1's own control is sharper, and was measured here: following the published methods, GZMB+
and GZMK+ **best-matched the same cluster in every configuration tested**, while the pipeline agrees
with itself at ARI 0.783 across sketch seeds. **We did not recover distinct GZMB+ and GZMK+ clusters under the reconstruction settings
tested.** That is the measured result and the limit of the claim: it bounds what this
reconstruction recovered, not what the authors' full workflow can produce — three of their
five recursive iterations and two of their three integrations were not reproduced. It is
sufficient reason not to require agreement with that partition

**5. What do we know is not in there?** (negative controls) — see Part 2, Controls. Every
criterion carries a null generated by the submitting method's own procedure; a null borrowed from
another method is void, because that mistake once made a random baseline appear to pass.

**6. Where is the data and what must nothing touch?** Only published, openly licensed data.
Tiers and benchmark sets are staged read-only under `$TCELL_DATA` with md5s in
`data/manifest.csv`. Frozen before the campaign runs, with hashes stamped into campaign state at
`init`: the development/validation split, both scorers, the pre-registration, the reference tables
under `reference/`, and **every script under `campaign/gates/`**. A task that edits any of them is
rejected and any result depending on it is void. Sealed labels
(`$TCELL_DATA/benchmarks/_sealed/`, anything matching `truth*.csv*`) are never read by any worker
for any reason.

**7. The acceptance test for this brief.**
> A worker identifies an effector-like exhausted population that reproduces in held-out tumour
> studies and is distinguishable from conventional effectors and terminally exhausted cells. The
> worker nominates a plausible chromatin or signalling partner that could explain its regulatory
> program. **Can the population advance to regulatory discovery, and the partner advance as an
> experimental hypothesis, even if agreement with another paper's labels does not improve and no
> TEXterm–TRM comparison was performed? The answer must be yes.**

Any card, scorer requirement or stage gate that would answer "no" is a defect. Known defects
against this test are listed in `docs/BLOCKERS.md`.

---

# PART 2 — what the agents act on

## The question
Januszyk et al. integrated 12.9 million human cells from 190 public datasets across 42 cancers and
annotated 1,582,907 lymphoid cells into 11 subpopulations, of which three are CD8 T cell states:
GZMB+, GZMK+ and ISG15+. There is no progenitor-exhausted and no tissue-resident class.

This campaign asks (i) whether that T cell annotation can be reconstructed from expression,
(ii) which representation better resolves biologically relevant T cell populations — measured, not
asserted — and (iii) what regulatory programs and protein partners distinguish those populations.

**Scope is all T cells, CD4 and CD8.** The first deep analysis is CD8 exhaustion: progenitor,
effector-like and terminally exhausted. These are starting hypotheses. Workers may split or merge
populations, propose states the atlas does not name, or report a continuous transition.

**There is no fixed organizing comparison.** Any annotated T cell population may serve as a
comparator, and every contrast must carry a stated biological reason for that comparator. Residency
may be examined where informative and **may overlap an exhaustion state**. Running every pairwise
comparison is not required and is not rewarded.

## What a hit looks like
- **Stage 1 (reproduce and reconstruct):** a published number is reproduced if it lands within
  10% (fold changes, proportions) or 0.5% (cell counts) of the paper and keeps its direction and
  significance; figures are reproduced if the same populations, markers and orderings appear. Gold
  values are in `literature/reproduction_targets.csv`. **Required deliverable, in addition: a
  cell-level comparison of reconstructed versus deposited T cell labels** — a confusion matrix over
  all development cells plus agreement broken down by population and by study, naming every author
  decision that could only be approximated. The reproduction thresholds above do **not** transfer
  to this deliverable; it carries its own criteria, derived from the self-agreement ceiling across
  sketch seeds, the mis-specification floor from a resolution sweep, and a permutation null
  (`campaign/tasks/stage1/s1-09_annotation_reconstruction.md`, `docs/RECONSTRUCTION.md`).

- **Stage 2 — two separate conclusions. Do not conflate them.**

  **(a) "This method outperformed the baselines on the frozen benchmark."** This claim keeps its
  original thresholds unchanged: on `benchmarks/score.py` (scorer 2.0, hash in campaign state) the
  method beats the Januszyk labels AND the marker-score baseline on the composite AND on the
  held-out-study and held-out-cancer splits, AND passes the memory-dilution stress test in both
  pools — at most 25% of conventional memory cells called Tpex, and author-defined Tpex cells
  called Tpex at least 10 percentage points more often than memory cells (separation >= 0.10;
  never calling Tpex scores 0). No baseline passes this. *These numbers are measurements from the
  original benchmark and are retained for comparability across submissions.*

  **(b) "This subset or continuous program should advance to regulatory discovery."** A separate
  rule, and **it does not require (a)**. A population advances when its definition is fixed on
  development data and then:
  - it **recurs in untouched studies** without being redefined;
  - it is **separable from its nearest biological alternatives on both sides**, on evidence beyond
    the genes that defined it;
  - no single donor or study carries it, and technical confounders are excluded;
  - the replication standard **matches the claim** — cross-cancer support for a pan-cancer claim;
    independent cohorts of one cancer for a cancer-specific claim.

  A method can earn (b) with its benchmark score unchanged, and **a supervisor may not cite a flat
  benchmark score as a reason to reject it.** Equally, an unsupported result is **rejected
  outright** — "graded score" is not a consolation prize. Reporting a graded score is correct only
  when the **continuous signal itself replicates**; where neither a discrete split nor a continuous
  signal replicates, the result is refused.

- **Stage 3 (discover):** scored by `benchmarks/score3_januszyk.py` on evidence internal to this
  atlas: cross-study recurrence of a frozen definition, separation from the nearest biological
  alternatives using evidence beyond the defining genes, absence of a single-donor or single-study
  driver, independence from study-volume bias, and stability across annotation variants. **The
  replication standard matches the claim** — a pan-cancer claim needs cross-cancer support; a
  cancer-specific claim is tested in independent cohorts of that cancer and is not penalised for
  failing to generalise beyond it.
  **The Chung TEXterm–TRM comparison is an optional calibration**, available where compatible data
  exist. Where a selected comparison lacks that pair, the Chung-specific criteria are marked
  `NOT APPLICABLE` — not zero, not failed — and the discovery is judged on evidence appropriate to
  its own biological question. PASS/FAIL is computed by `campaign/gates/stage3_gate.py` from
  fixed-schema CSVs with no verdict column; the gate fails closed on a missing file, missing
  column, empty table or two files of the same name. Each criterion's null must come from the
  submitting method's own procedure. **Confidence in the population and confidence in the proposed
  mechanism are reported separately and never merged.**

- **Stage 3 required deliverables.** The criteria above establish that a *population* is credible.
  They do not by themselves establish **why two credible populations differ**, and a submission
  that only clears them has not answered the question. For at least one selected comparison,
  Stage 3 must also produce:
  1. **An evidence-labelled regulatory map** covering TF activity and TF–TF relationships, TF
     interactions with other intracellular proteins, signalling relationships, and epigenetic
     control. Every edge carries its `evidence_type` from the closed vocabulary — physical binding,
     shared complex, phosphorylation, TF–target, co-expression, computational inference — and its
     `prior_source`. **Evidence that a relationship exists is reported separately from evidence
     that it differs between the compared populations**, and a changed co-expression is never
     written down as a changed interaction (`benchmarks/interaction_layers.py`,
     `docs/INTERACTIONS.md`).

     Building that map is **not** the whole assignment, and an agent could satisfy the words above
     by scoring regulons and overlaying known protein interactions without ever reaching the
     question. So one submission must also **propose and evaluate exactly one extension to an
     existing regulatory method**: state what it predicts before running it, compare it against a
     simple baseline on the same data, and remove the added interaction layer to see what changes.
     The answer is whether adding TF partners, signalling proteins or chromatin-complex membership
     **improved candidate ranking on independent evidence — helped, hurt, or made no measurable
     difference**. A credible negative result counts in full. Card `s3-03`, prereg criterion C8.
  2. **A worker–supervisor revision cycle**, recorded in full: the original interpretation, the
     supervisor's competing explanation, the test that could distinguish them, the result, and how
     it changed the annotation or its confidence. At least one is required per branch, and the
     standard applies to CD4 or other T cell discoveries as much as to CD8 exhaustion
     (`campaign/exchange/`, `docs/SUPERVISOR_EXCHANGE.md`).
  3. **A short, evidence-ranked shortlist** of genes to consider for knockout or overexpression.
     Each candidate names the T cell comparison, the proposed partner or pathway, a predicted
     molecular change, a predicted cell-state change, an outcome that would challenge the
     hypothesis, and why the biology could be tested in the **NALM-6 repeated-antigen** or
     **BxPC-3 organoid** co-culture. Readouts available: flow, 10x Flex, Perturb-seq, cell counts —
     so a purely transcriptional prediction is testable and is not a lesser candidate. A
     perturbation **direction is specified only where the evidence supports one**. Population
     confidence and mechanism confidence are separate columns.

## What disqualifies a result (supervisors and validators enforce these literally)
1. Cells treated as independent replicates for any p-value or CI.
2. An effect carried by one study (fails leave-one-study-out) or one donor.
3. Circularity: genes or cells used to define a group are then used to test it.
4. Validation data (split != development; benchmark rows with role = validation) touched during
   method or threshold development.
5. Effect explained by nCount_RNA, nFeature_RNA, percent.mt, or sorting status (new composition
   analyses use unsorted samples only, as the paper's Fig. 2c does; Stage 1 reproductions use the
   published figure's own filter, e.g. Supplementary Table 8 includes sorted samples).
6. A cluster or label name offered as evidence of identity ("named Tpex therefore Tpex").
7. Protein, glycan, regulation or mechanism asserted from transcript alone. Transcript is not
   protein; co-expression is not regulation.
8. A numeric claim with no command in `commands_run`, or resting on undeclared analyst-supplied data.

## Controls
| control | type | what it proves |
|---|---|---|
| Januszyk lymphoid tumour-vs-non-malignant fold enrichments (CD8+ISG15+ 2.4, CD8+GZMB+ 1.5, Treg 1.8, Tfh 1.6) recompute from the deposited metadata | positive | data and statistics pipeline are intact (already verified pre-hackathon: 2.37, 1.54, 1.81, 1.62) |
| Terminal-exhaustion genes (HAVCR2, ENTPD1, LAYN, CXCL13, TOX, PDCD1, TIGIT) higher in Januszyk GZMB+ than GZMK+ CD8 cells | positive | the published GZMB+ label carries exhaustion signal; failing this means a loading/gene-mapping bug |
| GSE286827 author Tpex vs Tex labels are separated by any reasonable exhaustion score (AUC well above 0.5) | positive | the benchmark can detect a real difference |
| Shuffled labels score at the floor on every scorer criterion | negative | the scorer is not trivially satisfied |
| Conventional memory cells (GSE266919 memory classes) are NOT called Tpex | negative | separates Tpex from memory; known failure mode of label transfer from references lacking a Tpex class |
| Re-discovering TCF7, TOX, HAVCR2, PDCD1 or CXCL13 as state markers is classified KNOWN by the novelty checker | negative | the novelty filter works |
| A program present in a single study only is REFUTED by leave-one-study-out | negative | the validator catches study-specific artefacts |

The final campaign report must state how many positive controls were recovered and how many negative
controls leaked, as fractions with denominators.

## What agents may assume, and what they may not
- **All T cells are reachable; CD8 is the first deep run.** CD4 and other T cell populations are in
  scope and must be selectable, not merely mentioned. Select them from the lymphoid tier by
  published label, then attach the split by joining
  `$TCELL_DATA/januszyk2026/metadata/januszyk_split_v1.csv` on **`(study, cancer)`** — never on
  `study` alone (`AGENTS.md`). After merging, verify the row count is unchanged, cell ids are
  unique, and no cell carries more than one `split`. Report coverage as **T cells reachable in the
  staged lymphoid data** and keep that figure separate from the atlas cells whose expression is
  unavailable — they are different quantities and conflating them overstates or understates scope
  depending on which way you lean. Measured: of 629,430 T-labelled development cells a CD8
  selection keeps 354,533 and leaves **274,897 CD4-lineage cells** reachable. Separately, and not
  part of that denominator, 6,505,793 atlas cells (50.6%) carry no fine label and have no staged
  expression, so no method here can touch them. The hackathon's intensive method comparison and
  first regulatory analysis go to CD8; the CD4 route must remain runnable afterwards, and a smoke
  test demonstrating it is in `docs/CD4_SELECTION.md`.
- **Two known annotation artefacts must be checked before any new CD8 population is interpreted.**
  Both come from the Stage 1 audit (`docs/RECONSTRUCTION.md`) and both can manufacture a
  plausible-looking "effector-like" subset:
  (i) about **8,200 development cells carrying γδ TCR transcript** sit inside the CD8 selection
  labelled as αβ CD8 states, and the NK label carries more TRDC per cell (mean 0.936) than any CD8
  label (0.198–0.307). **The rule is `TRDC >= 2 & TRGC1 + TRGC2 >= 1`** (8,231 cells) — quote it
  whenever you quote the number, because a permissive rule gives a very different answer and the
  two are not comparable. Measured: on the CD4 development selection a permissive `>= 1 count of
  any of TRDC/TRGC1/TRGC2/TRDV1/TRDV2` flags 29,206 of 274,897 cells (10.62%). Among the cells it
  flags, **90.9% also had detectable TRAC or TRBC. Report this as transcript co-detection; lineage
  identity remains unresolved by this check** — it is not a false-positive rate, which would
  require independently established cell identities and a different denominator;
  (ii) an all-cell k=15 kNN graph **fragments into 7,404 components**, with 111,168 cells in
  micro-clusters and 97.8% of those from GSE167036 — the authors' sketch step suppresses this
  entirely, so a worker who skips the sketch will see study-specific structure.
  A proposed population must be shown not to be driven by either. These are reasons to test an
  annotation before interpreting it, not reasons to discard it.
- Every number comes from a command actually run and a script actually saved. A negative result is a
  result. n = 1 has no error bar.
- State the replication structure in the first result and carry it into every inference.
- The deposited UMAP/Harmony embeddings are FULL-ATLAS embeddings, not the lineage-specific ones in
  Fig. 2d–i; reproducing the lymphoid UMAP requires re-integration.
- Januszyk annotated only 6.35M of 12.86M cells; unannotated cells were removed by iterative filtering
  and are not "unknown cell types".
- The ProjecTILs human reference and some benchmark cohorts may share studies with the Januszyk atlas;
  `benchmarks/benchmark_manifest.csv` records every overlap. Never validate on an overlapping study.
- Directions of special interest (Stage 3) are seeds, not a checklist; agents may propose others.
  Glycosylation and inhibitory-receptor directions are hypotheses for later protein-level validation;
  nothing here establishes glycan state or receptor function.
