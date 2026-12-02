# Research brief — tcell-exhaustion-v1
## Autonomous Agentic Discovery of T Cell Exhaustion Programs Across Human Cancers

> **Status: DRAFT for Trenton to edit.** Part 1 is written from Trenton's research-topic notes and
> must be read and corrected by him before launch (the harness template's rule: a brief nobody read
> has steered campaigns before). Part 2 is generated from Part 1 and is what agents act on.

# PART 1 — the scientist's answers (DRAFT)

**1. What are we asking, and what would we do differently depending on the answer?**
Are there conserved and cancer-specific CD8+ T cell exhaustion programs — progenitor (Tpex) versus
terminal (Tex) states, inhibitory-receptor combinations, regulators — that a 1.58-million-cell
pan-cancer lymphoid atlas (Januszyk et al. 2026) resolves only as three coarse CD8 states (GZMB+,
GZMK+, ISG15+)? If a better-benchmarked representation separates Tpex from Tex and from conventional
memory/effector cells across held-out studies and cancers, we adopt it as the lab's annotation
workflow and use its programs to prioritise inhibitory receptors for engineering and glycosylation
programs for multimodal follow-up. If nothing beats the published labels or a simple marker score,
that is the answer, and the lab keeps its effort on protein-level measurement.

**2. What would we have to see to believe it?**
A method "wins" only on a pre-registered scorer, on data it never saw while being developed, and only
if it beats both the published labels and a marker-score baseline. A biological finding needs a
donor/sample-level effect in at least three independent studies, survival of a statistical validator
trying to break it, replication in held-out studies or an external cohort, and a literature check.

**3. What would make us throw a result away?**
Cells used as replicates; one study driving the effect; signature circularity; depth, mitochondrial
or sorting confounds; any use of validation labels during development; a "novel" state that is a
known Tpex/Tex/memory marker under a new name; mechanism claimed from transcripts.

**4. What do we already know is in there?** (positive controls) — see Part 2, Controls.

**5. What do we know is not in there?** (negative controls) — see Part 2, Controls.

**6. Where is the data and what must nothing touch?** Only published, openly licensed data (the
hackathon rule). Data tiers and benchmark sets are staged read-only under `$TCELL_DATA` with md5s in
`data/manifest.csv`. The development/validation split (`data/januszyk_split_v1.csv`, sha256 in
`data/januszyk_split_v1.sha256.txt`) and the benchmark scorer (`benchmarks/score.py`) are frozen
before the campaign runs; their hashes are stamped into the campaign state at `init`.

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
- **Stage 3 (discover):** a finding is a hit only if it is CONFIRMED by a statistical validator,
  holds at the donor/sample level in at least three independent studies, replicates in held-out
  studies/cancers or an external benchmark cohort, and is NOVEL or PARTIALLY_KNOWN by the novelty
  checker.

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
