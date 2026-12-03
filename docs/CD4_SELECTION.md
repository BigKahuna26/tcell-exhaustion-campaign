# CD4 selection — feasibility smoke test on real staged data

**Status:** demonstration that the CD4 / non-CD8 T arm is reachable and analysable in the staged
lymphoid tier. This is not a CD4 analysis.
**Environment:** `tcell-campaign` (anndata 0.12.19, scanpy 1.11.5, pandas 2.3.3, h5py 3.16.0).
**Inputs (read-only):** `januszyk2026/full/januszyk_human_lymphoid_full.h5ad` (1,582,907 x 19,923),
`januszyk2026/metadata/januszyk_split_v1.csv`. The `small/` tier was not needed — the full tier
streams fast enough (below).
**Deviations:** none. No subsampling, no capping, no substituted input.

---

## 1. Selection rule

The staged lymphoid tier has an 11-value `obs['cellType_fine']` vocabulary and **zero unlabelled
cells** (0 NaN in `cellType_fine`, `study`, `cancer`). Six values are T cells.

```python
CD8_LABELS = ["Lym T CD8+/GZMK+", "Lym T CD8+/GZMB+", "Lym T CD8+/ISG15+"]
CD4_LABELS = ["Lym T CD4+/IL7R+", "Lym Treg FOXP3+", "Lym Tfh CXCL13+"]
cd4 = adata[adata.obs["cellType_fine"].isin(CD4_LABELS)]
```

Exact string match on the published label, no regex, no marker gating, no `cellType_fine_abbr`
(that column collapses to a single value and is unusable as a lineage key). Explicitly **excluded**:
`Lym NK KLRD1+`, `Lym Plasma JCHAIN+`, `Lym B naive IGHM+`, `Lym B mem BANK1`,
`Lym B germinal RGS13+`.

**n selected = 387,939** — CD4+/IL7R+ 189,321; Treg FOXP3+ 157,648; Tfh CXCL13+ 40,970.

The label set carries no CD4 naive/memory distinction: `Lym T CD4+/IL7R+` lumps naive, central
memory and effector memory. CD4 granularity in this atlas is three states, full stop.

## 2. Split join on (study, cancer) — verification

The packaged `split` column in `obs` was **dropped** and re-derived by join, so the join is tested
rather than assumed.

| check | value |
|---|---|
| split CSV rows / unique studies | 206 / 190 |
| duplicate (study, cancer) keys in split CSV | 0 |
| CD4 rows before merge | 387,939 |
| CD4 rows after merge | 387,939 |
| **row count unchanged by merge** | **True** (`validate="many_to_one"` passed) |
| (study, cancer) pairs in CD4 selection | 172 |
| CD4 pairs missing from split CSV | 0 |
| cells with null split after merge | 0 |
| **cell ids unique** | **True** (387,939 unique ids / 387,939 rows) |
| **max splits per cell id** | **1** (0 cells carry >1 split) |
| re-derived split vs packaged `obs['split']` | 387,939 agree / 0 disagree |

**Study-only join, for the record:** merging on `study` alone inflates the CD4 selection from
387,939 to **426,725 rows (+38,786)**. The documented hazard is real and reproduces here.

**CD4 selection by split:** development **274,897** · validation_study **87,022** ·
validation_cancer **26,020**.

## 3. Usable expression subset — all 274,897 CD4 development cells

No subsampling. `X` is raw integer counts (per-cell row sums match `obs.nCount_RNA` exactly).
Read with `anndata.io.sparse_dataset` CSR fancy-indexing in 20,000-cell blocks:
**27.1 s wall, 4.0 GB peak RSS** for the full pass.

- Genes detected in ≥1 cell: **19,921 / 19,923** (2 genes dead in this subset)
- Median counts per cell: **3,206** (IQR 1,836–6,210)
- Median genes per cell: **1,284** (mean 1,397)

Canonical marker detection rate (fraction of cells with ≥1 count):

| marker | all CD4 dev | CD4+/IL7R+ (141,503) | Treg FOXP3+ (106,547) | Tfh CXCL13+ (26,847) |
|---|---|---|---|---|
| CD4    | 0.273 | 0.209 | 0.345 | 0.325 |
| IL7R   | 0.670 | **0.776** | 0.552 | 0.586 |
| FOXP3  | 0.215 | 0.033 | **0.497** | 0.051 |
| CXCL13 | 0.092 | 0.041 | 0.050 | **0.524** |
| CTLA4  | 0.338 | 0.145 | 0.569 | 0.436 |
| CCR7   | 0.315 | 0.409 | 0.186 | 0.332 |

Each label's defining marker is the per-label maximum, but the enrichment is **not uniform** across
the three: FOXP3 in Treg is 14.9x / 9.8x the other two labels and CXCL13 in Tfh is 12.9x / 10.5x,
whereas **IL7R in `Lym T CD4+/IL7R+` is only 1.40x / 1.32x** (0.776 vs 0.552 and 0.586). IL7R is
broadly expressed across all three CD4 states and separates them weakly; the label's name overstates
its specificity. The subset is analysable and the Treg and Tfh labels are strongly marker-coherent
on real counts, but `Lym T CD4+/IL7R+` should be read as the residual non-Treg, non-Tfh CD4
compartment rather than as an IL7R-defined population.

## 4. Coverage — T cells reachable in the staged lymphoid data

Scope note (Trenton's wording): this table counts **T cells reachable in the staged lymphoid
data** only. It is not a statement about atlas cells whose expression is not staged; the brief
documents that separately and the two must not be added together.

| lineage | label | development | validation_study | validation_cancer | total |
|---|---|---|---|---|---|
| CD4 lineage | Lym T CD4+/IL7R+ | 141,503 | 38,431 | 9,387 | 189,321 |
| CD4 lineage | Lym Treg FOXP3+ | 106,547 | 38,431 | 12,670 | 157,648 |
| CD4 lineage | Lym Tfh CXCL13+ | 26,847 | 10,160 | 3,963 | 40,970 |
| **CD4 lineage** | **subtotal** | **274,897** | **87,022** | **26,020** | **387,939** |
| CD8 | Lym T CD8+/GZMK+ | 260,976 | 74,094 | 20,783 | 355,853 |
| CD8 | Lym T CD8+/GZMB+ | 83,411 | 27,319 | 7,493 | 118,223 |
| CD8 | Lym T CD8+/ISG15+ | 10,146 | 2,461 | 685 | 13,292 |
| **CD8** | **subtotal** | **354,533** | **103,874** | **28,961** | **487,368** |
| **All T** | | **629,430** | **190,896** | **54,981** | **875,307** |

T cells are 55.3% of the staged lymphoid tier (875,307 / 1,582,907).

*Verified coincidence:* `Lym T CD4+/IL7R+` and `Lym Treg FOXP3+` both have exactly **38,431**
validation_study cells. Checked directly — the two cell-id sets are disjoint (overlap 0). It is a
coincidence, not a join artefact. Flagging it so nobody re-opens it.

### Reconciliation against the prior audit

| prior figure | measured here | agreement |
|---|---|---|
| Lymphoid tier 1,582,907 cells | 1,582,907 | exact |
| CD8 intermediate 487,368 | 487,368 | exact |
| CD8 development 354,533 | 354,533 | exact |
| T-labelled development 629,430 | 629,430 | exact |
| "~274,897 CD4-lineage reachable" | 274,897 | exact |
| Split CSV 206 rows / 190 studies | 206 / 190 | exact |
| Study-only join duplicates rows | +38,786 rows on CD4 selection | confirmed |

**No disagreement with any prior figure.** Two items out of scope rather than disputed:

- The 6,505,793 unlabelled atlas cells (50.6%) with no staged expression are **not** in this file.
  Within the staged lymphoid tier the unlabelled fraction is **zero**. Coverage above is reachability
  inside the staged lymphoid data and says nothing about that separate deficit.
- The "0 studies span development and validation" measurement is a property of the split table, not
  of this selection; the CD4 selection inherits it (0 cells with >1 split, measured).

## 5. CD4-specific hazards

**The ProjecTILs human CD4 TIL map is off limits.** It is built from Zheng 2021 (GSE156728), and
`benchmarks/benchmark_manifest.csv` frozen-splits that accession by cancer type — BCL, ESCA, MM,
PACA are the **scored** `Zheng2021_CD8_validation` set. The leak is donor-level, not merely
label-level: the staged Zheng files are CD8-only, but a CD4 reference drawn from the same cohort
shares donors and libraries with cells that are scored. Using it would contaminate C1/C6.

**What is actually staged** (`benchmarks/projectils/`, inspected, nothing new staged):

| reference | cells | CD4 states | usable for CD4? |
|---|---|---|---|
| `CD8T_human_ref_v1.h5ad` | 10,045 | **0** — CD8.CM/EM/TEX/NaiveLike/TEMRA/TPEX/MAIT | no |
| `ref_TILAtlas_mouse_v1.h5ad` | 16,803 | **4** — Treg 2,168, Th1 1,660, Tfh 1,043, CD4_NaiveLike 503 (**5,374 CD4 cells**) | yes, cross-species |
| ProjecTILs human CD4 map | — | — | **not staged, and off limits** |

**Remaining options, in order of how little they cost:**

1. **The atlas's own development-split CD4 labels as the internal reference** — 274,897 labelled
   development cells, scored on validation_study (87,022) and validation_cancer (26,020). Zero new
   staging, respects the frozen split, and the labels are marker-coherent (§3). Ceiling: three
   states only, so no Th1/Th17/Th2 resolution.
2. **`ref_TILAtlas_mouse_v1` cross-species projection** — the only staged map with CD4 states, and
   Zheng-free by construction (mouse). Already carries a cross-species role in the manifest. Cost:
   a mouse→human transfer claim, 5,374 reference cells, and Th1/Tfh/Treg granularity that the human
   atlas labels cannot adjudicate.
3. **Literature-defined CD4 signature scoring, no reference map** — avoids the leak entirely and
   avoids a projection claim, but scores a signature rather than assigning a state.

There is **no staged, human, Zheng-free CD4 reference map**. Anything beyond the three options above
requires staging a new dataset, which is outside this task.

**Three further hazards measured on the data, not assumed:**

- **CD4 transcript is detected in only 27.3% of CD4-lineage cells.** A worker who gates on `CD4 > 0`
  loses ~73% of the population. The labels are cluster-level calls; per-cell marker gating is not a
  valid substitute and will look like a failed selection.
- **CD8A is detected in 14.3% and CD8B in 10.8% of the CD4 selection.** Ambient contamination plus
  the atlas's cluster-level labelling. A naive purity check will report alarming CD8 "contamination"
  that is expected and is not evidence the selection is wrong.
- **γδ carriage is far worse on the CD4 side than the documented CD8 figure, under a permissive
  rule.** 29,206 of 274,897 CD4 development cells (10.62%) detect ≥1 of TRDC/TRGC1/TRGC2/TRDV1/TRDV2;
  26,550 of those (90.9%) **also** detect TRAC or TRBC. Report that as **transcript
  co-detection; lineage identity remains unresolved by this check** — co-detection is consistent
  with ambient signal or dropout, but calling it a false-positive rate would require
  independently established cell identities and a different denominator. I could not reconcile this against the documented ~8,200 CD8
  figure because the rule behind that number is not stated in the brief — these are not comparable
  until the rule is pinned. Treat 10.62% as what the permissive rule flags, not as a γδ
  prevalence estimate and not as a measured error rate.

**Last one, a design hazard rather than a data one:** `Lym Tfh CXCL13+` is the nearest CD4 analogue
of an exhausted/dysfunctional state, and CXCL13 is also the defining marker of CD8 Tex. A CD4
"exhaustion" axis built on CXCL13 is confounded with the CD8 readout the campaign already scores.
The CD4 arm needs its own state definition before it can claim an exhaustion result.
