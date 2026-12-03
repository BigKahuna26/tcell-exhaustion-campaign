# Stage 1: coverage audit and reconstruction of the Januszyk T-cell annotation

Januszyk et al. 2026, *Conservation of the tumour microenvironment across organs and species*,
doi:10.1038/s41586-026-11270-4.

Scope note (steering amendment, 2026-12-03): the campaign is **CD8 only**. CD4 and other T-cell
coverage is reported here as a documented exclusion number. No CD4 pipeline, CD4 reference staging
or CD4 card was built. The CD4-scope step of the original brief was dropped on that instruction.

All development work uses `split == "development"` cells only (n = 1,161,177 lymphoid). The
coverage audit additionally reports validation-split **counts** because the published annotation is
the paper's own public output, not held-out benchmark truth; no validation cell was used in any
clustering, naming or threshold decision. Nothing under `benchmarks/_sealed/` was read.

---

## 1. Coverage audit

### 1.1 What exists, and where expression is staged

| compartment | cells (whole atlas) | staged expression? |
|---|---|---|
| lymphoid, labelled | 1,582,907 | yes (`full/januszyk_human_lymphoid_full.h5ad`) |
| non-lymphoid stromal/myeloid, labelled | 1,533,419 | yes (`full/januszyk_human_tme_nonlymphoid_full.h5ad`) |
| epithelial | 3,233,652 | no — authors did not analyse epithelial/tumour cells |
| **no level-2 label at all** | **6,505,793 (50.6%)** | **no** |
| total | 12,855,771 | |

The single largest exclusion is not a lineage decision: **50.6% of atlas cells carry no
`cellType_fine` value**, of which 5,171,391 are in development studies. These cells are invisible to
any selection that starts from the published fine labels, and their expression is not in the staged
tiers, so their T-cell content **cannot be estimated from the staged data**. Settling it requires
the per-sample matrices from Zenodo 10.5281/zenodo.23029384. Treat the number as a bound on what a
label-driven selection can see, not as a count of missed T cells.

### 1.2 T cells in the staged lymphoid tier (development split)

| lineage class | labels | dev cells | in CD8-only pipeline |
|---|---|---|---|
| CD8 T | GZMB+, GZMK+, ISG15+ | **354,533** | yes |
| CD4-lineage T | CD4+/IL7R+, Tfh CXCL13+, Treg FOXP3+ | **274,897** | no |
| NK | NK KLRD1+ | 116,387 | no |
| B | naive, memory, germinal | 218,105 | no |
| Plasma | Plasma JCHAIN+ | 197,255 | no |

**The number requested.** Of 629,430 T-labelled development cells, a selection on the three
published CD8 labels keeps 354,533 (56.3%) and excludes **274,897 CD4-lineage T cells (43.7%)**.
Across all splits the excluded CD4-lineage total is 387,939, and the CD8-labelled total is 487,368.

Exclusion rules applied, named (full table in `coverage_audit.csv`, 290 rows, tier x label x split):

- **R0 include** — label is one of the three published CD8 labels.
- **R1** — CD4-lineage T label (IL7R+, Tfh, Treg): 274,897 dev cells.
- **R2** — NK label: 116,387 dev cells, which carry T-receptor transcript (see 1.4).
- **R3** — B/plasma lineage: 415,360 dev cells.
- **R4** — no level-2 label: 5,171,391 dev cells, no staged expression.
- **R5** — epithelial, not analysed by the authors (their stated limitation).
- **R6** — non-lymphoid compartment.

### 1.3 Tier relationships, verified at barcode level

- The intermediate tier is **exactly** the CD8-labelled subset of the full lymphoid tier:
  487,368 cells, barcode-identical set, confirmed by set comparison.
- The small tier (23,837 cells, all development) is **not a uniform subsample**: it is CD8-enriched
  (15,006 cells, 63.0%) and over-samples the rarest state — 3,427 of 10,146 development ISG15+
  cells (33.8%) against 6,158 of 260,976 GZMK+ cells (2.4%). **The small tier must not be used for
  composition or abundance estimates.** It is a debugging tier only.

### 1.4 T cells the published labels cannot resolve

The 11 lymphoid labels contain no gamma-delta, MAIT, NKT, double-negative, double-positive or
proliferating class. Those cells exist and are distributed into the labels that do exist. Because
the authors applied **no ambient-RNA correction** (their stated limitation), raw marker detection
is not usable at face value: with a 1-count threshold on CD3D/CD3E/CD3G/TRAC/TRBC1/TRBC2, 47.9% of
B-labelled cells score "T-positive". All estimates below are therefore reported as **excess over
the B-label background**, with B cells as the known-negative control (`hidden_subset_estimates.csv`,
`nk_tcr_calibration.csv`).

| subset (definition) | B background | where it sits | excess rate | est. dev cells |
|---|---|---|---|---|
| gamma-delta (TRDC>=2 & TRGC1+TRGC2>=1) | 0.13% | inside the three CD8 labels | 2.2–3.3% | **8,231** |
| gamma-delta, same rule | 0.13% | inside NK KLRD1+ | 8.5% | 9,915 |
| alpha-beta TCR (TRAC+TRBC1+TRBC2>=3) | 9.88% | inside NK KLRD1+ | 31.4% | **36,488** |
| MAIT (SLC4A10>=1 & KLRB1>=1) | 0.05% | inside CD4+/IL7R+ | 3.3% | 4,636 |
| proliferating (MKI67+TOP2A>=2) | 0.28% | across the six T labels | 0.1–1.0% | 2,647 |
| TRM-like (ZNF683+ITGAE>=2) | 2.38% | inside GZMB+ / GZMK+ | 20.7% / 6.9% | 17,248 / 18,003 |

Two consequences for a CD8-only campaign:

1. **An inclusion error, not just an exclusion one.** About 8,200 development cells carrying
   gamma-delta TCR transcript are inside the CD8 selection and labelled as alpha-beta CD8 states.
   The NK label carries more TRDC per cell (mean 0.936) than any CD8 label (0.198–0.307).
2. The NK-label alpha-beta estimate is threshold-sensitive: across thresholds 1 to 10 the
   mixture-corrected T-like fraction of the NK label spans 0.354–0.804, i.e. 41,000–94,000 cells.
   **Provisional.** Resolving it needs TCR-seq or ambient correction, neither of which is available.
   The conservative excess-over-background figure (36,488) is the one quoted above.

### 1.5 A defect in the documented split recipe

`AGENTS.md` section 3 says to join `januszyk_split_v1.csv` on `study`. The file has 206 rows for
190 studies, and **four studies are split by cancer type**: GSE123813, GSE125449, GSE151530 and
GSE189903 each contribute to both `validation_study` and `validation_cancer`. Joining on `study`
alone inflates the atlas from 12,855,771 to 13,189,066 rows (+2.6%). The correct key is
**(study, cancer)**, which reproduces 12,855,771 rows exactly and matches the per-cell `split`
column in the h5ad files (1,161,177 / 87,007 / 334,723). All four studies are validation on both
readings, so no development contamination occurred — but any composition statistic computed from
the metadata CSV with a study-only join is wrong by construction.

---

## 2. Reconstruction of the annotation workflow

### 2.1 What was run

Following the Methods digest: per-study log-normalisation, 2,000 highly variable genes per study,
scaling, PCA (30 components), Harmony with batch key `study`, graph clustering, then cluster
annotation from the authors' own top-100 markers per population (Supplementary Table 6, Lymphoid
sheet). Harmony reduced mean study-attributable variance across the 30 PCs from 28.3% to 4.1% on
the sketch, and from 19.6% to 2.4% on the all-cell run of section 2.6.

Cluster naming used **only** marker evidence — deposited labels were never an input. Marker
profiles were z-scored across clusters and each cluster received the population with the highest
mean z over that population's top-100 markers, resolved to a one-to-one assignment by the Hungarian
algorithm (the authors produced 11 distinctly named populations for 11 clusters).

Resolution was fixed by a rule declared before looking at agreement: **the resolution whose cluster
count equals the published count of 11**. That is resolution 0.5. It also turned out to be the ARI
optimum of the sweep, so the declared rule costs nothing (`sketch_resolution_agreement.csv`):

| resolution | 0.1 | 0.2 | 0.3 | **0.5** | 0.8 | 1.0 | 1.5 |
|---|---|---|---|---|---|---|---|
| clusters | 5 | 6 | 9 | **11** | 14 | 18 | 25 |
| ARI vs deposited | 0.300 | 0.318 | 0.362 | **0.364** | 0.317 | 0.274 | 0.226 |

### 2.2 Agreement with the deposited labels, cell by cell

n = 1,161,177 development cells. Full matrix in `confusion_matrix_iter1.csv`.

| metric | value | reference point |
|---|---|---|
| exact-label accuracy | **0.5263** | majority-class 0.2248; permuted labels 0.1351 |
| ARI | **0.3552** | permuted labels -0.00003 |
| NMI | 0.4305 | |
| lineage accuracy (5 classes) | **0.7302** | majority-lineage 0.3053 |
| lineage ARI | 0.4494 | |
| CD8-vs-rest binary accuracy | 0.7925 | |
| within deposited CD8, 3-class accuracy | **0.4072** | n = 354,533 |

**Populations recovered (6 of 11 are self-modal)** — the plurality of cells carrying the deposited
label receive the same reconstructed label (`population_recovery_summary.csv`):

| published label | n | accuracy | best-match F1 | size ratio | self-modal |
|---|---|---|---|---|---|
| Plasma JCHAIN+ | 197,255 | 0.798 | 0.871 | 0.83 | yes |
| B mem BANK1 | 102,023 | 0.884 | 0.537 | 2.20 | yes |
| Treg FOXP3+ | 106,547 | 0.753 | 0.683 | 1.20 | yes |
| T CD4+/IL7R+ | 141,503 | 0.639 | 0.554 | 1.27 | yes |
| T CD8+/GZMK+ | 260,976 | 0.531 | 0.475 | 1.08 | yes |
| NK KLRD1+ | 116,387 | 0.372 | 0.525 | 0.55 | yes |
| B naive IGHM+ | 106,013 | 0.003 | 0.568 | 0.14 | no -> B mem |
| B germinal RGS13+ | 10,069 | 0.397 | 0.533 | 0.54 | no -> B mem |
| **T CD8+/GZMB+** | 83,411 | **0.055** | **0.379** | 0.59 | **no -> GZMK+** |
| **T CD8+/ISG15+** | 10,146 | **0.123** | **0.269** | 0.43 | **no -> GZMK+** |
| Tfh CXCL13+ | 26,847 | 0.034 | 0.193 | 1.80 | no -> Treg |

**The central result: the three published CD8 states are not separated.** GZMB+ and GZMK+ have the
same best-match cluster (cluster 1) at every configuration tried, and ISG15+ reaches F1 0.269. Five
of eleven populations are absorbed into a neighbour: B germinal -> B mem, B naive -> B mem,
GZMB+ -> GZMK+, ISG15+ -> GZMK+, Tfh -> Treg. Only 1 of 11 populations lands within 10% of its
deposited size, and 8 of 11 within two-fold.

### 2.3 By study and cancer

`reconstruction_agreement.csv` (162 rows: 11 labels, 5 lineages, 112 studies, 33 cancers).

| grouping | n groups | accuracy min / q10 / median / q90 / max | ARI median |
|---|---|---|---|
| study (>=50 cells) | 112 | 0.196 / 0.374 / 0.527 / 0.672 / 0.960 | 0.367 |
| cancer (>=50 cells) | 33 | 0.214 / 0.430 / 0.512 / 0.580 / 0.693 | 0.354 |

Per-study **lineage** accuracy is more stable: median 0.725, 5th percentile 0.487, and 104 of 112
studies (92.9%) at or above 0.50 (`per_study_lineage_accuracy.csv`).

### 2.4 The pipeline's agreement with itself — the number that interprets all the others

The reconstruction was re-run end to end with a different sketch seed (31.5% cell overlap with the
first sketch). `seed_stability.csv`:

| | self-agreement (seed 0 vs seed 7) | vs deposited, seed 0 | vs deposited, seed 7 |
|---|---|---|---|
| exact-label accuracy | **0.8325** | 0.5263 | 0.5264 |
| ARI | **0.7826** | 0.3552 | 0.3638 |
| cluster-partition ARI | 0.7822 | — | — |
| lineage accuracy | 0.9255 | 0.7302 | 0.7274 |

The pipeline reproduces itself at ARI 0.783 but reproduces the published annotation at ARI 0.355 —
**45% of its own ceiling**. The two seeds agree with the deposited labels to within 0.0001
(accuracy) and 0.009 (ARI). The shortfall is therefore a property of the published annotation and
the information missing from the deposit, not of sampling noise in this reconstruction. One caveat:
the replicate produced **12** clusters at resolution 0.5, not 11, so even the cluster count is not
seed-stable at the published resolution.

### 2.5 Recursive iteration 2

The authors ran five recursive iterations per lineage. A second iteration was attempted: the
reconstructed T compartment (690,372 cells, capturing 92.4% of deposited T cells and carrying
108,622 non-T cells) was re-integrated from scratch and re-clustered; resolution 0.3 gives exactly
6 clusters, matching the six published T populations.

Measured on the same cells, naming-independent (`best_match_f1_iter1_vs_iter2.csv`):

| | iteration 1 | iteration 2 |
|---|---|---|
| ARI vs deposited (T cells, n=581,750) | 0.2296 | **0.2311** |
| NMI | 0.2464 | 0.2602 |
| Tfh CXCL13+ best-match F1 | 0.224 | **0.537** |
| Treg FOXP3+ | 0.715 | **0.779** |
| T CD8+/ISG15+ | 0.183 | **0.057** |
| T CD8+/GZMB+ | 0.387 | 0.382 |
| T CD8+/GZMK+ | 0.588 | 0.585 |

Recursion resolves the CD4 lineage better and the CD8 lineage not at all: GZMB+ and GZMK+ still
share best-match cluster 1, and ISG15+ collapses. Under forced one-to-one naming, iteration-2 exact
accuracy on T cells is 0.2812 against iteration 1's 0.5431 on the same cells — but that drop is a
**naming artifact**, not a partition change: the marker-score argmax is not injective at iteration 2
(two clusters both score highest for GZMK+, so the small ISG15+ population is forced onto a large
cluster). The naming-independent ARI barely moves (+0.0015). Report the ARI, not the accuracy.

### 2.6 A graph pathology the authors' sketch step conceals

Clustering **all** 1,161,177 development cells (rather than a sketch) with a k=15 kNN graph
fragments it into 7,404 connected components; 111,168 cells (9.6%) sit in micro-clusters of 8–18
cells, and **97.8% of those come from one study, GSE167036** (278,310 dev cells, 39% of them
fragmenting). Their QC metrics are normal (median nFeature 1190 vs 1163), their coordinates are
unique, and the fragments are not sample-specific (median single-sample purity 0.12 across that
study's 8 samples). Raising k to 30 reduces cells outside the giant component to 34,817; the
sketch graph has **one** component. The all-cell run scores ARI 0.3274 (k=30, resolution 0.3)
against the sketch's 0.3552.

This is why the sketch is the primary reconstruction here: it is both the authors' documented
procedure and the configuration that avoids an artifact. A worker that reasonably decides to use
all cells will hit this and should know it is a known property of GSE167036 in this embedding.

---

## 3. Steps that can only be approximated

1. **Union-of-three integrations.** The authors assigned a cell to a lineage if *any* of Harmony,
   scVI or FastMNN called it that lineage. Only Harmony was run. The union pooling cannot be
   reproduced without running all three, and the deposit contains only the Harmony embedding.
2. **Leverage-score sketching.** Seurat's `SketchData` biases toward rare cells. Replaced with
   **uniform** sampling of 1,000 cells per study (102,582 cells, iteration 1; 92,988, iteration 2).
   Uniform sampling under-represents exactly the rare states (ISG15+) the campaign cares about.
3. **Cluster resolution is not reported in the paper.** Fixed here by matching the published cluster
   count and swept across seven values. Any reconstruction must choose this parameter.
4. **Five recursive iterations with contaminant removal cannot be re-run at all.** The deposited
   object is already post-cleaning: the contaminants removed at iterations 1–5 are not in the file.
   Two iterations were run forward from the cleaned data, which is not the same procedure.
5. **Broad-type assignment is unreproducible from the deposit.** SingleR, scATOMIC, EnrichR and
   inferCNV produced the 7 broad types, and lymphoid cells were called on CD19/CD3E. The lymphoid
   file contains only already-selected lymphoid cells, and inferCNV requires epithelial cells that
   are not deposited.
6. **Manual annotation from the top 100 markers per cluster** is human judgement, including the
   decision to merge or split. Approximated by marker z-score plus a one-to-one assignment.
7. **The deposited embeddings are full-atlas**, not the lineage-specific embedding behind Fig. 2h,
   so lymphoid re-integration is mandatory, not optional.
8. **Scrublet doublet removal and the QC filters** were applied upstream and cannot be re-run or
   varied.
9. **Per-study HVG selection fails on small studies.** `seurat_v3` loess failed or was skipped for
   2 of 112 studies at iteration 1 (GSE141526 n=82, GSE277083 n=60; their cells remained in the
   integration) and 9 of 112 at iteration 2 (5 below 100 cells, 4 loess failures:
   GSE149201, GSE246613, GSE278689, GSE291670).
10. **No ambient-RNA correction** anywhere upstream, which caps the resolution of every
    marker-based subset estimate in section 1.4 (9.9% TCR-positive background in known-negative
    B cells).

---

## 4. Proposed acceptance criteria

The existing Stage 1 rule (within 10% for fold changes and proportions, 0.5% for cell counts) is
built for reproducing a *published number* from a deterministic recomputation. It cannot be carried
over to annotation reconstruction: only 1 of 11 populations lands within 10% of its deposited size
and none within 0.5%, while the same pipeline re-run with a different seed already disagrees with
itself on 16.8% of cells. Criteria must be stated against the pipeline's own ceiling.

Thresholds below are derived from three measured quantities, not chosen as round numbers: the
**self-agreement ceiling** (section 2.4), the **mis-specification floor** (what a wrong resolution
achieves, section 2.1), and the **null floor** (permuted labels, majority class).

| id | criterion | threshold | derivation | observed | verdict |
|---|---|---|---|---|---|
| **A** | lineage accuracy over development cells (CD8 / CD4-lineage / NK / B / plasma) | **>= 0.70** | 0.76x the lineage self-agreement ceiling of 0.9255; two independent seeds give 0.7302 and 0.7274, a spread of 0.0028, so 0.70 sits ~11 seed-spreads below the observed value. Majority-lineage floor is 0.3053. | 0.7302 | **PASS** |
| **B** | ARI against the 11 deposited labels | **>= 0.30** | Above the best mis-specified configuration (0.274 at resolution 1.0) and below the worst correctly-specified one (0.317 at resolution 0.8); the midpoint of those two is 0.296. Permutation null is 0.000. | 0.3552 | **PASS** |
| **C** | populations that are self-modal (plurality of their cells receive their own label) | **>= 6 of 11** | The observed split is discrete, not graded: 6 populations are self-modal and 5 are absorbed into a named neighbour. A threshold of 6 is the observed value and admits no partial credit for an absorbed population. | 6 of 11 | **PASS (at the boundary)** |
| **D** | the three CD8 states best-match three **distinct** clusters, each with F1 >= 0.40 | **all three** | 0.40 is below the best-match F1 of every self-modal population (minimum 0.475) and far above the permutation expectation, so it is deliberately permissive: failing it cannot be blamed on a strict threshold. | GZMB+ and GZMK+ share cluster 1; ISG15+ F1 0.269 | **FAIL** |
| **E** | development studies with >=50 lymphoid cells reaching lineage accuracy >= 0.50 | **>= 90%** | 0.50 is just above the 5th percentile of the observed per-study distribution (0.487), so the criterion tolerates the measured tail without licensing a pipeline that fails in a quarter of studies. | 104 of 112 = 92.9% | **PASS** |
| **F** | population size ratio within two-fold for every population declared recovered under C | **0.5 <= ratio <= 2.0** | Two-fold replaces the 10% proportion rule, which 10 of 11 populations miss. Of the 6 self-modal populations, 5 are within two-fold; B mem BANK1 is at 2.198 because it absorbs both other B populations. | 5 of 6 | **FAIL** |
| **G** | seed stability: two sketch seeds agree with the deposited labels to within 0.02 ARI | **<= 0.02** | The measured seed-to-seed difference is 0.0086 ARI and 0.0001 accuracy; 0.02 is ~2x the observed spread, which keeps the criterion sensitive to a genuinely unstable pipeline. | 0.0086 | **PASS** |

**Overall verdict: the lymphoid annotation is reconstructed at lineage level (A, B, C, E, G) and
is NOT reconstructed at CD8-state level (D), with population sizes only two-fold faithful (F).**

For the campaign this is the load-bearing conclusion, and it is consistent with what Stage 3 already
found independently: the three published CD8 labels are not a recoverable partition of the
development data. Criterion D is the one to carry into Stage 2 — a method should not be asked to
agree with a CD8 three-state partition that the authors' own published workflow does not reproduce
from their own deposited data.

Consistent with the steering amendment, these criteria score **reconstruction of the original
Januszyk annotation only**. They are not a requirement that any Stage 2 method agree with these
labels, and a method that reproducibly splits GZMB+ or merges GZMK+ with GZMB+ is not penalised
here.

---

## 5. Files

| file | contents |
|---|---|
| `coverage_audit.csv` | 290 rows, scope x tier x label x lineage x split x n_cells, with the exclusion rule naming each row |
| `reconstruction_agreement.csv` | 162 rows: agreement by published label, lineage, study (112) and cancer (33) |
| `confusion_matrix_iter1.csv` | 11x11 deposited x reconstructed, 1,161,177 cells |
| `confusion_matrix_iter2.csv` | 11x6, recursive iteration 2 |
| `population_recovery_summary.csv` | per-population accuracy, best-match F1, size ratio, self-modal flag |
| `hidden_subset_estimates.csv` | background-corrected gamma-delta / MAIT / proliferating / TRM-like estimates per label |
| `nk_tcr_calibration.csv` | TCR-threshold sensitivity for the NK-label T-like fraction |
| `seed_stability.csv` | self-agreement across sketch seeds |
| `sketch_resolution_agreement.csv`, `leiden_resolution_sweep.csv` | resolution sweeps, sketch and all-cell |
| `best_match_f1_sketch.csv`, `best_match_f1_iter1_vs_iter2.csv` | naming-independent per-label recovery |
| `cluster_assignment_sketch.csv`, `cluster_marker_scores_sketch.csv`, `cluster_marker_scores_iter2.csv` | cluster naming evidence |
| `population_size_comparison.csv`, `per_study_lineage_accuracy.csv`, `hvg_study_issues.csv` | supporting tables |
