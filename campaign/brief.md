# Research brief — tcell-exhaustion-v1
## Autonomous Agentic Discovery of T Cell Exhaustion Programs Across Human Cancers

> **Status: DRAFT — awaiting Trenton's read.** Part 1 was rewritten by the agent on 2026-12-03 from
> Trenton's research-topic notes, this session's measured results, and his stated priorities
> (epigenetic remodellers; reduced state sets are acceptable). **He has not yet read or corrected it**,
> and the harness template's rule stands: a brief nobody read has steered campaigns before. Treat the
> scientific judgements in Part 1 as the agent's reconstruction until he signs off. Part 2 is
> generated from Part 1 and is what agents act
> on. The campaign is built on four papers: Januszyk et al. 2026 (the atlas), Yoon et al. (the
> autonomous-campaign precedent), Chung et al. 2026 Nature 651:1077 (TF programming, the Stage 3
> template) and Masopust et al. 2026 (the nomenclature all state names follow).

# PART 1 — the scientist's answers

**1. What are we asking, and what would we do differently depending on the answer?**
Two linked questions. First: can CD8 exhaustion states be annotated well enough, across human
cancers, to support regulatory analysis? The Januszyk atlas resolves 1,582,907 lymphoid cells into
11 subpopulations of which only three are CD8 states (GZMB+, GZMK+, ISG15+) — no progenitor-exhausted
class and no tissue-resident class. Second, conditional on the first: which transcription factors and
**chromatin regulators** are selectively active in terminal exhaustion versus residency, and which
receptors do they control?

The two are not independent, and that is the point of the campaign. Measured on the frozen reference
baseline, the TEXterm-versus-TRM contrast that Chung's entire result rests on **cannot be formed on
the Januszyk labels at all** — there is no TEX class and no TRM class, so criteria C1 and C3 return
NOT ASSESSABLE. Annotation is not a warm-up for the regulatory analysis; it is the rate-limiting step.

What we do differently: if a method beats the published labels and the baselines on the pre-registered
scorer, we adopt it as the lab's annotation workflow and run its labels through Stage 3 to prioritise
transcription factors, chromatin regulators and inhibitory receptors for Perturb-seq, as Chung did
with 19 TFs. If a better annotation unlocks C1/C3 where the published labels could not, that gain is
attributable to the annotation and is itself the result. If nothing beats the published labels or the
simple baselines, that is the answer, and the lab keeps its effort on protein-level measurement.

**2. What would we have to see to believe it?**
A method wins only on a pre-registered scorer, on data it never saw during development, and only if it
beats the published labels and the baselines. Stage 2 uses `benchmarks/score.py` (scorer 2.0) against
three baselines; Stage 3 uses `benchmarks/score3.py` (scorer 3.0) against four, scored on criteria
C1-C7 and E1-E3 fixed in `benchmarks/STAGE3_PREREG.md` before launch. Every threshold that decides
something is computed by a gate script in `campaign/gates/`, from a fixed-schema CSV the worker
produces; no worker writes its own verdict. A biological finding needs a donor- or sample-level effect
in at least three independent studies, survival of a statistical validator trying to break it,
replication in held-out studies or an external cohort, and a literature check.

Two numbers calibrate expectations, both measured here and both in the pre-registration. The simple
expression baseline recovers 15 of Chung's 34 TEXterm single-taskers (24 of 34 on Chung's own pairwise
criterion); the full SCENIC pipeline recovers 3, because only 11 of the 34 ever obtain a regulon. A
sophisticated method is not assumed to be a better one.

**3. What would make us throw a result away?**
Cells used as replicates; one study or one donor driving the effect; signature circularity; depth,
mitochondrial or sorting confounds; any use of validation labels during development; a "novel" state
that is a known Tpex/Tex/memory marker under a new name; mechanism claimed from transcripts; a state
name used without a marker-level definition (Masopust Box 2, enforced by `campaign/hooks.py`); and any
C1/C3 number produced from a surrogate contrast where the substrate has no TEX-like and TRM-like pair.
A recall figure obtained by calling most of the TF universe selective is not a result: `score3.py`
voids C1 above a 40% call rate, because Chung called 34 of 695.

**4. What do we already know is in there?** (positive controls) — see Part 2, Controls. The
pre-registered regulatory positive controls are Chung's 34 TEXterm and 20 TRM single-taskers
(`reference/chung_tf_reference.csv`) and, for the chromatin layer, PBAF — ARID2, PBRM1 and BRD7 are
the top chronic-selective hits in the Baxter screen and are the paper's own conclusion
(`reference/baxter_epi_reference.csv`).

**5. What do we know is not in there?** (negative controls) — see Part 2, Controls. Every criterion
carries a null built by the method's own procedure under permuted labels, not a null borrowed from
another method; handing one method another's null file made a random baseline appear to pass.

**6. Where is the data and what must nothing touch?** Only published, openly licensed data (the
hackathon rule). Data tiers and benchmark sets are staged read-only under `$TCELL_DATA` with md5s in
`data/manifest.csv`. The development/validation split (`data/januszyk_split_v1.csv`, sha256 in
`data/januszyk_split_v1.sha256.txt`), both benchmark scorers (`benchmarks/score.py`,
`benchmarks/score3.py`), the pre-registration (`benchmarks/STAGE3_PREREG.md`), the two reference
tables under `reference/` and **every script under `campaign/gates/`** are frozen before the campaign
runs; their hashes are stamped into campaign state at `init`. A task that edits a gate script, a
scorer, a reference table or the pre-registration is rejected, and any result depending on it is void.
Sealed labels (`$TCELL_DATA/benchmarks/_sealed/`, anything matching `truth*.csv*`) are never read by
any worker for any reason.

---

# PART 2 — what the agents act on

## The question
Januszyk et al. (Nature 2026) integrated 12.9 million human cells from 190 public datasets and 42
cancers and annotated 1,582,907 lymphoid cells into 11 subpopulations, of which only three are CD8 T
cell states: GZMB+ ("tumour-reactive exhausted"), GZMK+ and ISG15+ ("IFN-primed"). This campaign asks
(i) whether that annotation reproduces, (ii) which analytical representation best resolves CD8
exhaustion states — measured, not asserted — and (iii) what biology the better representation reveals
that the coarse one hides. Zheng et al. (Science 2021) already resolved CD8 states and exhaustion
transition paths across 21 cancers; every stage-3 claim must say what it adds beyond that work.

## What a hit looks like
- **Stage 1 (reproduce):** a published number is reproduced if it lands within 10% (fold changes,
  proportions) or 0.5% (cell counts) of the paper and keeps its direction and significance; figures
  are reproduced if the same populations, markers and orderings appear. Gold values are in
  `literature/reproduction_targets.csv`.
- **Stage 2 (method):** a method is adopted only if, on the frozen scorer (`benchmarks/score.py`,
  hash in campaign state), it beats the Januszyk labels AND the marker-score baseline on the composite
  AND on the held-out-study and held-out-cancer splits, AND passes the memory-dilution stress test in
  both pools: it calls at most 25% of conventional memory cells "Tpex" AND calls author-defined Tpex
  cells "Tpex" at least 10 percentage points more often than memory cells (separation >= 0.10; never
  calling Tpex scores 0). No baseline passes this (benchmarks/CALIBRATION.md, benchmark v2). A
  continuous representation can win; it is scored through the same interface.
- **Stage 3 (discover):** scored by the frozen `benchmarks/score3.py` (scorer 3.0, hash in campaign
  state) on the criteria fixed in `benchmarks/STAGE3_PREREG.md` — C1-C7 for transcription factors and
  receptors, E1-E3 for chromatin regulators — against four published baselines
  (`benchmarks/stage3_baselines.csv`). The bar to beat is `expression_z`, composite 0.487; the frozen
  SCENIC reference baseline scores below it. **PASS/FAIL is computed by `campaign/gates/stage3_gate.py`
  from the submission's fixed-schema CSVs; a worker never writes its own verdict**, and the gate fails
  closed on a missing file, a missing column, an empty table or two tasks producing the same filename.
  On top of the score, a finding is a hit only if it is CONFIRMED by a statistical validator, holds at
  the donor/sample level in at least three independent studies, replicates in held-out studies/cancers
  or an external benchmark cohort, and is NOVEL or PARTIALLY_KNOWN by the novelty checker. Each
  criterion's null must come from the submitting method's own procedure under permuted labels.
  Where the substrate has no TEX-like and TRM-like pair, C1/C3 are reported NOT ASSESSABLE and never
  estimated from a surrogate (`benchmarks/STAGE3_PREREG.md` section 10).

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
