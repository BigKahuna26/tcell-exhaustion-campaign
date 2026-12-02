# Benchmark label definitions (Stage 2 scorer inputs)

Frozen on 2026-11-26. Every count below was computed from the staged h5ad files (raw counts, `X`) built by the
fetch scripts in `benchmarks/fetch/`. Detection = fraction of cells with at least one UMI (or read) for the gene.
Per-label detection of all nine markers for every labelled dataset is in `marker_detection_by_label.csv`.

## Scorer criteria referenced in `benchmark_manifest.csv`

| code | criterion |
|---|---|
| C1 | accuracy against independent (author) labels |
| C2 | generalisation to held-out donors, studies and cancer types |
| C3 | biological conservation after batch correction |
| C4 | Tpex versus memory/effector discrimination (memory-dilution pools) |
| C5 | rare states and calibrated uncertainty |
| C6 | robustness to sequencing depth and platform |
| C7 | compute (wall time, peak memory on the fixed validation sets) |

## Roles and the no-overlap rule

* **development**: methods may train, tune and select on these (Januszyk atlas, Zheng 2021 development split, GSE179994).
* **reference**: label-transfer reference atlases; development-side (ProjecTILs human CD8, sketched human CD8, mouse TIL).
* **validation**: scored only, never used for development, tuning, marker selection or threshold choice (Zheng 2021
  validation split, Zheng CHOL Smart-seq2, GSE286827 both files, GSE266919).
* No dataset or donor is in both roles. The single split dataset is GSE156728 (Zheng 2021), split by cancer type
  (development BC, OV, RC, UCEC, THCA, FTC; validation BCL, ESCA, MM, PACA, plus CHOL Smart-seq2): 0 donors and 0
  cancer types shared.
* GSE286827 Tpex/Tex labels are held-out validation only. They may not be used to train a classifier, pick marker
  genes, set a threshold or choose a resolution. Using them in any way before scoring invalidates the C1/C4/C5 scores.
* GSE179994 is development, not validation: 5 of its 36 donors (P1, P10, P14, P15, P35) contribute 2,474 cells to the
  ProjecTILs human CD8 reference, so validating on it would score a reference-trained method on part of its training data.
* Do not use the ProjecTILs human **CD4** TIL map: it is built from Zheng 2021 data (literature-track finding) and would
  leak into the Zheng validation split. It is not staged.

## Datasets and labels

### GSE286827 - Cha et al. 2025 Cell Rep Med (HNSCC, neoadjuvant durvalumab +/- tremelimumab), doi:10.1016/j.xcrm.2025.102408
**Label column `tpex_subcluster`** in `GSE286827_TumorSpecific_CD8T.h5ad` (16,599 cells, 16 donors, 30 samples).
How the labels were made (paper, STAR Methods): clonotypes were called with scRepertoire `CTstrict`; CD8 T cells sharing
a clonotype with any cell of the CXCL13+ Tex cluster were taken as tumour-reactive, re-processed with Seurat and
re-clustered; clusters were named Tpex1, Tpex2, Tex, HSP+, IFN+, Prolif. The authors describe Tpex1/Tpex2 as
GZMK-high with memory-associated genes (LMNA, AHNAK), Tpex2 as KLRB1+IL7R+, and Tex as CXCL13-high with ITGAE, ENTPD1,
CXCR6, TIGIT, LAG3, HAVCR2, KRT86, TNFRSF9. The labels are cluster names inside a TCR-gated subset; there is no protein,
functional or fate-mapping confirmation in the deposit.

| label | n_cells | SELL | CCR7 | IL7R | TCF7 | PDCD1 | HAVCR2 | ENTPD1 | TOX | CXCL13 |
|---|---|---|---|---|---|---|---|---|---|---|
| HSP+ | 1932 | 0.09 | 0.06 | 0.14 | 0.01 | 0.61 | 0.43 | 0.42 | 0.34 | 0.75 |
| IFN+ | 852 | 0.17 | 0.16 | 0.21 | 0.03 | 0.49 | 0.30 | 0.23 | 0.29 | 0.45 |
| Prolif | 341 | 0.11 | 0.12 | 0.18 | 0.02 | 0.68 | 0.48 | 0.52 | 0.43 | 0.74 |
| Tex | 6843 | 0.09 | 0.06 | 0.15 | 0.01 | 0.63 | 0.56 | 0.54 | 0.41 | 0.83 |
| Tpex1 | 4501 | 0.11 | 0.24 | 0.23 | 0.08 | 0.40 | 0.16 | 0.09 | 0.24 | 0.24 |
| Tpex2 | 2130 | 0.12 | 0.20 | 0.53 | 0.07 | 0.41 | 0.20 | 0.25 | 0.19 | 0.32 |

Parent cluster of each tumour-specific cell (`GSE286827_CD8T_all.h5ad`, column `cd8t_subcluster`, 43,192 cells, 29 donors):

| cd8t_subcluster (parent) | Tpex1 | Tpex2 | Tex | HSP+ | IFN+ | Prolif | not_tumor_specific |
|---|---|---|---|---|---|---|---|
| CXCL13+Tex | 2274 | 1432 | 5446 | 741 | 536 | 116 | 9673 |
| GZMK+T | 897 | 73 | 109 | 61 | 164 | 6 | 5277 |
| Tdys | 578 | 81 | 639 | 224 | 70 | 10 | 2774 |
| Tmem | 377 | 456 | 158 | 84 | 31 | 1 | 4927 |
| Tprolif | 142 | 44 | 265 | 36 | 20 | 207 | 1085 |
| Tstr | 233 | 44 | 226 | 786 | 31 | 1 | 2857 |

2,274 of the 4,501 Tpex1 cells and 1,432 of the 2,130 Tpex2 cells sit in the authors' own CXCL13+Tex parent cluster:
the two clusterings disagree on what is exhausted.

### GSE266919 - Zhang et al. 2025 Cancer Cell (advanced TNBC), doi:10.1016/j.ccell.2025.01.007
**Label column `Subset`** (127,782 CD8 cells, 43 donors, 76 samples, biopsy sites breast / lymph node / liver / chest wall).
Author cluster names. Used only as the memory negative class.

| label | n_cells | SELL | CCR7 | IL7R | TCF7 | PDCD1 | HAVCR2 | ENTPD1 | TOX | CXCL13 |
|---|---|---|---|---|---|---|---|---|---|---|
| CD8_MAIT-KLRB1 | 6138 | 0.07 | 0.12 | 0.90 | 0.16 | 0.09 | 0.01 | 0.00 | 0.09 | 0.00 |
| CD8_Tcm-CXCR4 | 5993 | 0.07 | 0.08 | 0.22 | 0.05 | 0.23 | 0.11 | 0.03 | 0.26 | 0.24 |
| CD8_Teff-GNLY | 11009 | 0.13 | 0.05 | 0.38 | 0.07 | 0.05 | 0.04 | 0.01 | 0.11 | 0.01 |
| CD8_Tem-CCL4 | 17237 | 0.15 | 0.18 | 0.44 | 0.13 | 0.13 | 0.03 | 0.01 | 0.19 | 0.05 |
| CD8_Tex-GZMB | 10624 | 0.09 | 0.06 | 0.12 | 0.03 | 0.35 | 0.38 | 0.19 | 0.33 | 0.61 |
| CD8_Tex-ISG15 | 6140 | 0.17 | 0.11 | 0.25 | 0.09 | 0.24 | 0.25 | 0.09 | 0.20 | 0.36 |
| CD8_Tex-MKI67 | 3120 | 0.24 | 0.14 | 0.15 | 0.08 | 0.46 | 0.40 | 0.22 | 0.51 | 0.58 |
| CD8_Tex-PDCD1 | 11523 | 0.06 | 0.04 | 0.10 | 0.05 | 0.53 | 0.41 | 0.09 | 0.40 | 0.76 |
| CD8_Tisg-ISG15 | 4584 | 0.19 | 0.23 | 0.43 | 0.11 | 0.15 | 0.05 | 0.02 | 0.16 | 0.03 |
| CD8_Tn-CCR7 | 20011 | 0.26 | 0.41 | 0.68 | 0.26 | 0.13 | 0.02 | 0.01 | 0.14 | 0.04 |
| CD8_Tsem-EOMES | 13037 | 0.16 | 0.12 | 0.38 | 0.14 | 0.11 | 0.03 | 0.01 | 0.14 | 0.10 |
| CD8_Tstr-HSPA1A | 18366 | 0.19 | 0.16 | 0.45 | 0.20 | 0.10 | 0.02 | 0.01 | 0.13 | 0.05 |

* Memory negatives (pool A): `CD8_Tn-CCR7` and `CD8_Tem-CCL4`.
* `CD8_Tcm-CXCR4` is **not** a memory negative: SELL and CCR7 are detected in 7% and 8% of its cells (lower than
  Tem-CCL4) while PDCD1, TOX and CXCL13 are detected in 23%, 26% and 24%. It is scored separately as pool C.
* `CD8_Tsem-EOMES` is excluded from negatives: the authors describe Tsem as TCF7+ stem-like effector memory cells,
  which may overlap Tpex biology.

### GSE156728 - Zheng et al. 2021 Science (pan-cancer T cells), doi:10.1126/science.abe6474
**Label column `meta.cluster`** (17 CD8 meta-clusters, from `GSE156728_metadata.txt.gz`). Names are the authors' state
abbreviation plus one marker gene (Tn, Tm, Tem, Temra, Tk, Trm, Tex, ISG, MAIT); `CD8.c14.Tex.TCF7` is the TCF7+
exhausted (Tpex-like) meta-cluster. The authors' meta-cluster assignment code is in their Zenodo deposit
(10.5281/zenodo.5461803, per the literature track; not re-run here).

| meta.cluster | development | validation |
|---|---|---|
| CD8.c01.Tn.MAL | 4576 | 2303 |
| CD8.c02.Tm.IL7R | 11951 | 3533 |
| CD8.c03.Tm.RPS12 | 3222 | 1259 |
| CD8.c04.Tm.CD52 | 4581 | 1965 |
| CD8.c05.Tem.CXCR5 | 11867 | 5084 |
| CD8.c06.Tem.GZMK | 3163 | 1459 |
| CD8.c07.Temra.CX3CR1 | 8733 | 2969 |
| CD8.c08.Tk.TYROBP | 624 | 314 |
| CD8.c09.Tk.KIR2DL4 | 1634 | 697 |
| CD8.c10.Trm.ZNF683 | 13947 | 4401 |
| CD8.c11.Tex.PDCD1 | 2082 | 843 |
| CD8.c12.Tex.CXCL13 | 6627 | 3472 |
| CD8.c13.Tex.myl12a | 230 | 224 |
| CD8.c14.Tex.TCF7 | 579 | 178 |
| CD8.c15.ISG.IFIT1 | 1985 | 530 |
| CD8.c16.MAIT.SLC4A10 | 2313 | 1151 |
| CD8.c17.Tm.NME1 | 381 | 212 |

| label | n_cells | SELL | CCR7 | IL7R | TCF7 | PDCD1 | HAVCR2 | ENTPD1 | TOX | CXCL13 |
|---|---|---|---|---|---|---|---|---|---|---|
| CD8.c01.Tn.MAL | 4576 | 0.64 | 0.78 | 0.95 | 0.49 | 0.11 | 0.05 | 0.02 | 0.09 | 0.01 |
| CD8.c02.Tm.IL7R | 11951 | 0.06 | 0.16 | 0.74 | 0.14 | 0.29 | 0.06 | 0.02 | 0.18 | 0.01 |
| CD8.c03.Tm.RPS12 | 3222 | 0.08 | 0.09 | 0.47 | 0.11 | 0.17 | 0.08 | 0.04 | 0.19 | 0.04 |
| CD8.c04.Tm.CD52 | 4581 | 0.07 | 0.07 | 0.52 | 0.14 | 0.19 | 0.06 | 0.02 | 0.19 | 0.03 |
| CD8.c05.Tem.CXCR5 | 11867 | 0.16 | 0.25 | 0.42 | 0.18 | 0.23 | 0.06 | 0.02 | 0.30 | 0.02 |
| CD8.c06.Tem.GZMK | 3163 | 0.08 | 0.16 | 0.31 | 0.11 | 0.34 | 0.09 | 0.04 | 0.37 | 0.05 |
| CD8.c07.Temra.CX3CR1 | 8733 | 0.16 | 0.02 | 0.37 | 0.06 | 0.05 | 0.11 | 0.01 | 0.19 | 0.00 |
| CD8.c08.Tk.TYROBP | 624 | 0.10 | 0.06 | 0.34 | 0.20 | 0.08 | 0.05 | 0.01 | 0.26 | 0.01 |
| CD8.c09.Tk.KIR2DL4 | 1634 | 0.12 | 0.08 | 0.44 | 0.26 | 0.09 | 0.19 | 0.06 | 0.29 | 0.01 |
| CD8.c10.Trm.ZNF683 | 13947 | 0.04 | 0.12 | 0.60 | 0.10 | 0.41 | 0.13 | 0.06 | 0.27 | 0.03 |
| CD8.c11.Tex.PDCD1 | 2082 | 0.04 | 0.04 | 0.10 | 0.03 | 0.52 | 0.51 | 0.18 | 0.57 | 0.22 |
| CD8.c12.Tex.CXCL13 | 6627 | 0.08 | 0.06 | 0.18 | 0.04 | 0.51 | 0.52 | 0.40 | 0.65 | 0.41 |
| CD8.c13.Tex.myl12a | 230 | 0.03 | 0.03 | 0.13 | 0.01 | 0.40 | 0.40 | 0.15 | 0.47 | 0.22 |
| CD8.c14.Tex.TCF7 | 579 | 0.45 | 0.42 | 0.60 | 0.33 | 0.39 | 0.15 | 0.16 | 0.51 | 0.22 |
| CD8.c15.ISG.IFIT1 | 1985 | 0.12 | 0.20 | 0.48 | 0.10 | 0.39 | 0.18 | 0.10 | 0.26 | 0.04 |
| CD8.c16.MAIT.SLC4A10 | 2313 | 0.04 | 0.20 | 0.88 | 0.17 | 0.25 | 0.04 | 0.03 | 0.22 | 0.02 |
| CD8.c17.Tm.NME1 | 381 | 0.35 | 0.32 | 0.52 | 0.21 | 0.38 | 0.20 | 0.11 | 0.31 | 0.11 |
| CD8.c01.Tn.MAL | 13 | 0.85 | 0.85 | 1.00 | 0.92 | 0.38 | 0.15 | 0.08 | 0.46 | 0.23 |
| CD8.c02.Tm.IL7R | 17 | 0.71 | 0.59 | 1.00 | 0.35 | 0.53 | 0.35 | 0.29 | 0.65 | 0.59 |
| CD8.c03.Tm.RPS12 | 4 | 0.75 | 0.75 | 1.00 | 0.75 | 0.25 | 0.25 | 0.25 | 0.75 | 0.25 |
| CD8.c05.Tem.CXCR5 | 58 | 0.83 | 0.69 | 1.00 | 0.43 | 0.60 | 0.28 | 0.16 | 0.62 | 0.45 |
| CD8.c06.Tem.GZMK | 2 | 0.50 | 0.50 | 1.00 | 0.00 | 0.00 | 0.50 | 0.00 | 0.50 | 0.50 |
| CD8.c07.Temra.CX3CR1 | 97 | 0.77 | 0.55 | 1.00 | 0.34 | 0.33 | 0.19 | 0.16 | 0.49 | 0.26 |
| CD8.c09.Tk.KIR2DL4 | 20 | 0.90 | 0.75 | 1.00 | 0.30 | 0.60 | 0.70 | 0.20 | 0.55 | 0.55 |
| CD8.c10.Trm.ZNF683 | 7 | 0.86 | 0.86 | 1.00 | 0.43 | 1.00 | 0.57 | 0.00 | 0.86 | 1.00 |
| CD8.c12.Tex.CXCL13 | 47 | 0.89 | 0.62 | 1.00 | 0.21 | 1.00 | 1.00 | 0.49 | 0.81 | 1.00 |
| CD8.c14.Tex.TCF7 | 2 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 0.50 | 0.00 | 0.50 | 0.50 |
| CD8.c16.MAIT.SLC4A10 | 33 | 0.76 | 0.76 | 1.00 | 0.52 | 0.36 | 0.21 | 0.18 | 0.70 | 0.15 |
| CD8.c01.Tn.MAL | 2303 | 0.66 | 0.66 | 0.94 | 0.61 | 0.09 | 0.03 | 0.02 | 0.05 | 0.01 |
| CD8.c02.Tm.IL7R | 3533 | 0.11 | 0.21 | 0.66 | 0.14 | 0.27 | 0.06 | 0.04 | 0.14 | 0.03 |
| CD8.c03.Tm.RPS12 | 1259 | 0.11 | 0.09 | 0.49 | 0.10 | 0.14 | 0.06 | 0.03 | 0.11 | 0.06 |
| CD8.c04.Tm.CD52 | 1965 | 0.09 | 0.07 | 0.45 | 0.09 | 0.21 | 0.09 | 0.04 | 0.16 | 0.06 |
| CD8.c05.Tem.CXCR5 | 5084 | 0.17 | 0.26 | 0.38 | 0.15 | 0.28 | 0.05 | 0.02 | 0.24 | 0.03 |
| CD8.c06.Tem.GZMK | 1459 | 0.12 | 0.12 | 0.22 | 0.12 | 0.33 | 0.15 | 0.07 | 0.31 | 0.07 |
| CD8.c07.Temra.CX3CR1 | 2969 | 0.19 | 0.01 | 0.36 | 0.09 | 0.07 | 0.10 | 0.01 | 0.17 | 0.00 |
| CD8.c08.Tk.TYROBP | 314 | 0.04 | 0.02 | 0.22 | 0.20 | 0.13 | 0.06 | 0.00 | 0.35 | 0.01 |
| CD8.c09.Tk.KIR2DL4 | 697 | 0.05 | 0.06 | 0.49 | 0.16 | 0.09 | 0.13 | 0.05 | 0.18 | 0.03 |
| CD8.c10.Trm.ZNF683 | 4401 | 0.11 | 0.12 | 0.50 | 0.09 | 0.39 | 0.19 | 0.11 | 0.22 | 0.09 |
| CD8.c11.Tex.PDCD1 | 843 | 0.11 | 0.07 | 0.18 | 0.02 | 0.62 | 0.58 | 0.28 | 0.46 | 0.46 |
| CD8.c12.Tex.CXCL13 | 3472 | 0.16 | 0.07 | 0.26 | 0.02 | 0.64 | 0.64 | 0.64 | 0.54 | 0.73 |
| CD8.c13.Tex.myl12a | 224 | 0.06 | 0.03 | 0.24 | 0.01 | 0.51 | 0.48 | 0.42 | 0.44 | 0.63 |
| CD8.c14.Tex.TCF7 | 178 | 0.33 | 0.38 | 0.78 | 0.26 | 0.47 | 0.23 | 0.38 | 0.56 | 0.57 |
| CD8.c15.ISG.IFIT1 | 530 | 0.21 | 0.14 | 0.37 | 0.07 | 0.40 | 0.29 | 0.26 | 0.31 | 0.33 |
| CD8.c16.MAIT.SLC4A10 | 1151 | 0.09 | 0.16 | 0.92 | 0.17 | 0.26 | 0.06 | 0.08 | 0.15 | 0.02 |
| CD8.c17.Tm.NME1 | 212 | 0.49 | 0.33 | 0.47 | 0.18 | 0.35 | 0.34 | 0.29 | 0.28 | 0.15 |

### GSE179994 - Liu et al. 2022 Nat Cancer (NSCLC, anti-PD-1 + chemotherapy), doi:10.1038/s43018-021-00292-8 - development
**Label column `cluster`**: `Non-exhausted`, `Tex`, `Prolif.` are the only CD8 state labels in the public metadata. The
GZMK+ Tex precursors the paper describes have no separate label and fall within these classes, so `Non-exhausted` is
not a negative class for Tpex.

| label | n_cells | SELL | CCR7 | IL7R | TCF7 | PDCD1 | HAVCR2 | ENTPD1 | TOX | CXCL13 |
|---|---|---|---|---|---|---|---|---|---|---|
| Non-exhausted | 47498 | 0.08 | 0.17 | 0.36 | 0.12 | 0.25 | 0.05 | 0.03 | 0.19 | 0.16 |
| Prolif. | 2161 | 0.14 | 0.13 | 0.19 | 0.07 | 0.60 | 0.47 | 0.38 | 0.54 | 0.52 |
| Tex | 9997 | 0.05 | 0.04 | 0.14 | 0.02 | 0.65 | 0.49 | 0.35 | 0.46 | 0.75 |

### ProjecTILs references - Andreatta et al. 2021 Nat Commun, doi:10.1038/s41467-021-23324-4 - reference
**Label column `functional.cluster`.** Human CD8 TIL map v1 (10,045 cells; 1,400 in the sketched map, a strict subset
with identical labels): CD8.NaiveLike, CD8.CM, CD8.EM, CD8.TEMRA, CD8.TPEX, CD8.TEX, CD8.MAIT. These are cluster-level
annotations. The per-cell signature gate stored in the same object (`scGate_multi`) agrees with `functional.cluster`
for 488/898 CD8.TPEX cells, 1587/2000 CD8.TEX, 1226/1646 CD8.NaiveLike and
408/972 CD8.TEMRA cells (scGate has no CM class).

| label | n_cells | SELL | CCR7 | IL7R | TCF7 | PDCD1 | HAVCR2 | ENTPD1 | TOX | CXCL13 |
|---|---|---|---|---|---|---|---|---|---|---|
| CD8.CM | 2000 | 0.17 | 0.39 | 0.82 | 0.30 | 0.20 | 0.03 | 0.04 | 0.09 | 0.10 |
| CD8.EM | 2000 | 0.12 | 0.19 | 0.32 | 0.15 | 0.27 | 0.08 | 0.04 | 0.22 | 0.11 |
| CD8.MAIT | 529 | 0.05 | 0.18 | 0.99 | 0.12 | 0.20 | 0.03 | 0.04 | 0.14 | 0.04 |
| CD8.NaiveLike | 1646 | 0.65 | 0.76 | 0.94 | 0.55 | 0.09 | 0.03 | 0.07 | 0.06 | 0.06 |
| CD8.TEMRA | 972 | 0.15 | 0.03 | 0.30 | 0.07 | 0.15 | 0.07 | 0.01 | 0.15 | 0.02 |
| CD8.TEX | 2000 | 0.10 | 0.10 | 0.26 | 0.07 | 0.51 | 0.41 | 0.42 | 0.30 | 0.60 |
| CD8.TPEX | 898 | 0.17 | 0.53 | 0.64 | 0.50 | 0.34 | 0.07 | 0.36 | 0.31 | 0.70 |

Mouse TIL atlas v1 (16,803 cells): CD8_NaiveLike, CD8_EffectorMemory, CD8_EarlyActiv, CD8_Tpex, CD8_Tex, CD4_NaiveLike,
Th1, Tfh, Treg. `X` is integer UMI counts except for the 410 Singer-study cells, which hold TPM-like values
(`obs.counts_scale == 'non_integer'`); exclude or rescale them before any count-based model.

## Memory-dilution pools (criterion C4) - `memory_dilution_pools_v2.csv`, seed 20261207 (benchmark v2)

| pool | truth_class | cells |
|---|---|---|
| A_cross_cohort_50pct | memory_negative | 16599 |
| A_cross_cohort_50pct | other_tumour_specific | 3125 |
| A_cross_cohort_50pct | tex | 6843 |
| A_cross_cohort_50pct | tpex | 6631 |
| B_within_cohort_v2 | memory_negative | 2856 |
| B_within_cohort_v2 | other_tumour_specific | 3125 |
| B_within_cohort_v2 | tex | 6843 |
| B_within_cohort_v2 | tpex | 6631 |
| C_tcm_label_sensitivity | tcm_low_confidence | 5993 |

* **Pool A (cross-cohort, unchanged from v1):** all 16,599 GSE286827 tumour-specific cells plus 16,599 GSE266919 naive and
  effector-memory cells (8,912 CD8_Tn-CCR7, 7,687 CD8_Tem-CCL4, from 43 donors). Shipped inside `zhang_mix` together with
  pool C and 16,599 other GSE266919 CD8 cells, so the negatives are not identifiable by file.
* **Pool B (within-cohort control, v2):** the 2,856 GSE286827 CD8 cells labelled Tmem that are not tumour-specific, are
  5-prime and come from samples that also contain tumour-specific cells (30 samples, 16 patients), plus every
  tumour-specific cell of those samples (all 16,599). Same samples, same chemistry. v1 also used 2,071 3-prime Tmem cells
  and Tmem from samples without tumour-specific cells, which identified negatives without biology. Shipped as `cha_mix`.
* **Pool C:** the 5,993 CD8_Tcm-CXCR4 cells, reported separately as a label-quality sensitivity analysis.
* Metrics: Tpex recall on the tpex cells, memory->Tpex rate on the memory negatives of each pool, separation = recall -
  rate. Floors: rate <= 0.25 and separation >= 0.10 in pools A and B (scorer 2.0).

## Known failure modes (documented before any method runs)

1. **Label transfer from naive/memory-versus-Tex references calls memory cells Tpex.** In the ProjecTILs human CD8 map
   TPEX has the highest CCR7 (0.53) and TCF7 (0.50) detection of any non-naive state, above CD8.CM (CCR7 0.39,
   TCF7 0.30; CM is higher for IL7R, 0.82 vs 0.64), and it also carries CXCL13 (0.70) and PDCD1 (0.34). A query memory
   cell with CCR7/TCF7 reads plus any activation transcript can therefore score closer to TPEX than to CM, and
   reference-based callers have no "none of these" option unless one is built in. GSE286827 Tpex2 is itself
   KLRB1+IL7R+ (authors), which makes Tpex2-versus-memory the hardest case. Pools A and B measure this directly.
2. **Transcript-level dropout of PDCD1, TOX and TCF7 in true Tpex.** Measured joint detection:

| file | label | n | PDCD1 | TOX | TCF7 | PDCD1 & TCF7 | PDCD1 & TOX & TCF7 |
|---|---|---|---|---|---|---|---|
| GSE286827_TumorSpecific_CD8T.h5ad | Tpex1 | 4501 | 0.401 | 0.235 | 0.076 | 0.019 | 0.005 |
| GSE286827_TumorSpecific_CD8T.h5ad | Tpex2 | 2130 | 0.409 | 0.192 | 0.072 | 0.022 | 0.002 |
| GSE286827_TumorSpecific_CD8T.h5ad | Tex | 6843 | 0.626 | 0.406 | 0.01 | 0.006 | 0.003 |
| CD8T_human_ref_v1.h5ad | CD8.TPEX | 898 | 0.342 | 0.313 | 0.5 | 0.155 | 0.055 |
| CD8T_human_ref_v1.h5ad | CD8.TEX | 2000 | 0.51 | 0.298 | 0.07 | 0.031 | 0.009 |
| CD8T_human_ref_v1.h5ad | CD8.CM | 2000 | 0.202 | 0.09 | 0.304 | 0.061 | 0.008 |

   A gate requiring all three transcripts keeps 0.5% of author Tpex1 and 0.2% of Tpex2 cells, and 5.5% of the ProjecTILs
   CD8.TPEX cells it was meant to define. TCF7 is detected in 7-8% of author Tpex cells. Single-cell gates on these
   genes measure capture depth, not state; use pseudobulk, signatures with a matched-detectability null, or
   probabilistic calls with uncertainty (C5), and never report a TCF7-negative call as evidence against Tpex.
3. **Author cluster names are not evidence.** Examples in this suite: GSE266919 `CD8_Tcm-CXCR4` has lower naive/memory
   marker detection than its Tem neighbour (SELL 0.07 vs 0.15, CCR7 0.08 vs 0.18, TCF7 0.05 vs 0.13) and exhaustion
   markers at the level of `CD8_Tex-ISG15` (PDCD1 0.23 vs 0.24, TOX 0.26 vs 0.20, CXCL13 0.24 vs 0.36); GSE286827 puts about half of its Tpex1 and
   two-thirds of its Tpex2 cells in its own CXCL13+Tex parent cluster; GSE179994 `Non-exhausted` contains the
   precursors its paper studies; Zheng names are a state guess plus one marker gene. Score against labels, but report
   label quality (`marker_detection_by_label.csv`) next to every accuracy number and never use a label name to
   justify a biological claim.
4. **Cross-cohort negatives reward batch separation.** Pool A mixes two cohorts, chemistries and cancers; pool B is the
   control. Report both.
5. **Shared studies hide in references.** ProjecTILs human CD8 includes GSE179994 (hence its development role) and the
   GSE123813 cSCC cohort that Januszyk also uses; the ProjecTILs human CD4 map is built from Zheng 2021. Check reference
   composition (`obs.Cohort`, `obs.GEO_RNA`) before declaring any dataset held out.
6. **Mixed count scales.** The mouse TIL atlas `X` mixes UMI counts with TPM-like values (Singer, 410 cells); the Zheng
   CHOL file is Smart-seq2 read counts. Do not pool either with 10x UMI data without handling scale.
