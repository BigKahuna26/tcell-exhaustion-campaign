# Methods digest — Januszyk et al. 2026, *Nature*

**Conservation of the tumour microenvironment across organs and species.** Januszyk M, Lu JM, … Norton JA, Delitto D, Longaker MT. doi:10.1038/s41586-026-11270-4. Received 30 Oct 2023; accepted 7 Oct 2026. Licence: CC BY-NC-ND 4.0 (stated in the PDF on p.12). The local PDF is a pre-issue version ("Published online: xx xx xxxx"), so check page numbers against the issue version before final citation.

Page references (p.) are PDF pages of `januszyk2026_tme_conservation.pdf`. SI p. means pages of the Supplementary Information PDF. ST = Supplementary Table. Everything below is paraphrased from the paper. Points marked **[obs]** are this digest's own observations from the supplementary tables, not claims made by the authors.

## 1. Data sources and accessions
- **Search** (p.13): GEO and ArrayExpress, Jan 2014 to Jul 2025. Search strings: cancer/tumour/carcinoma AND single-cell/single-nucleus, plus organism. 3,975 datasets screened (2,168 human, 1,807 mouse). 210 human and 79 mouse passed inclusion.
- **Inclusion criteria**: at least 3 samples from primary tumour or non-malignant tissue; droplet-based platform; solid, non-CNS tumour; some stromal cells present. Mouse studies also had to be a GEMM or orthotopic model and untreated.
- **Final cohort** (p.2, p.13): 190 human datasets with 2,855 samples, and 68 mouse datasets with 526 samples. Together that is 258 datasets, 3,381 samples, 42 cancer types and more than 15.4 M cells. Human cells number 12,855,771 (Fig. 2a legend, p.4); mouse cells number about 2.5 M.
  - **[obs]** ST1 has 190 human rows summing to 2,855 samples and 68 mouse rows summing to 526. ST3 lists 2,855 human samples: 2,311 tumour, 467 adjacent, 77 normal.
- **Deposits** (p.18):
  - Zenodo 10.5281/zenodo.23029384 (CC0): count matrices as 10x HDF5, per-cell metadata, and Harmony and UMAP embeddings.
  - Code of record: Zenodo 10.5281/zenodo.23027610 and GitHub `michaeljanuszyk/scTME`.
  - Web atlas: tmeatlas.stanford.edu.
  - New bulk RNA-seq of CAFs: GSE348821.
  - TCGA data via TCGAbiolinks.
  - Comparison atlases: Nofech-Mozes, Nieto, Kang and Han.
- **[obs] Overlap check against benchmark candidates.** GSE156728, GSE120575, GSE179994, GSE180268, GSE178341, GSE286827 and GSE266919 are not in ST1. GSE123813 (Yost BCC, used in the ProjecTILs human demonstration) is in ST1.

## 2. Preprocessing and QC (p.13–14)
- **Object construction and gene symbols:** per-sample Seurat objects in R 4.2.2. Gene symbols harmonised with biomaRt v2.56 to GRCh38.p14 or GRCm39. Count matrices checked to be integer-valued.
- **Cell filters** (ED Fig. 1b, p.20): nFeature_RNA > 200, mitochondrial fraction < 20%, and nFeature_RNA ≥ 95th percentile removed as a doublet precaution. The Methods sentence on p.13 garbles the mitochondrial threshold; the ED legend gives the clear version.
- **Doublets:** Scrublet with default parameters, called through zellkonverter.
- **No ambient-RNA correction.** CellBender and SoupX could not be used because most deposits lack unfiltered matrices (stated limitation, p.14).
- **Scale:** BPCells bit-packed on-disk matrices. A leverage-score sketch of 1,000 cells per dataset was used for integration and then projected to all cells.

## 3. Integration
- **First pass on sketched cells** (p.14): Seurat v4.9.9.9050 run per study. The version string is as printed; **[obs]** the functions named (`SketchData`, `IntegrateLayers`) belong to the Seurat v5 API. Steps: log-normalise, 2,000 HVGs, scale, PCA with npcs = 30. Then Harmony, scVI and FastMNN, each with batch key = `study` and no covariate regression. UMAP used dims 1:30 and min.dist 0.001. Cluster resolution "varied based on dataset" and the values are not reported.
- **scIB comparison (ST5):**

  | Metric | Harmony | FastMNN | scVI |
  |---|---|---|---|
  | ARI | 0.630 | 0.439 | 0.304 |
  | NMI | 0.634 | 0.581 | 0.577 |
  | ASW | 0.553 | 0.535 | 0.520 |
  | Isolated-label ASW | 0.720 | 0.662 | 0.684 |
  | Isolated-label F1 | 0.148 | 0.113 | 0.418 |
  | Batch ASW | 0.753 | 0.810 | 0.870 |

- **Choice of Harmony:** Harmony was used for all later steps. **[obs]** scVI scored best on batch ASW and isolated-label F1, so the choice weights bio-conservation over batch mixing.
- **Cross-species step** (p.14): mouse genes converted to human symbols with NicheNet `convert_mouse_to_human_symbols` (v2.0.4), then Harmony per dataset. Checked two ways: cluster co-incidence correlation heatmaps, and SCTransform with `FindTransferAnchors`/`TransferData` label transfer on dims 1:30 (SI Fig. 24).

## 4. Annotation strategy
- **Broad types** (p.14; ED Fig. 1): canonical markers plus SingleR, scATOMIC, EnrichR and inferCNV v1.14.2 give 7 broad types. Lymphoid cells are called on CD19/CD3E.
- **Union pooling:** each cell is assigned to a lineage if any of the 3 integrations called it that lineage.
- **Recursive cleaning per lineage:** split by dataset, log-normalise, 2,000 HVGs, scale, PCA 30, Harmony, UMAP, cluster, annotate from the top 100 markers per cluster, remove contaminants, repeat.
  - The human lymphoid atlas took 5 iterations; the mouse lymphoid atlas took 4.
  - **[obs]** Endothelial is given as 4 iterations in one sentence and 6 in the next.
- **Output:** 45 human and 44 mouse final populations. scTME (an R package building on SingleR; default `level = 2`, i.e. 45 subpopulations; `max.cells` 50,000) transfers these labels to new data.

## 5. Lymphoid / CD8 taxonomy (human)
- **Totals:** 1,580,785 lymphoid cells (Fig. 2h legend, p.4) in 11 subpopulations (p.6): 3 CD4, 3 CD8, 1 NK, 3 B and 1 plasma.
- **Defining genes:** one population-defining gene per state, from the SI Fig. 10 dot plot (SI p.19), with descriptions from ST7.

| Subpopulation | Defining gene(s) | Authors' description |
|---|---|---|
| T CD8+/GZMB+ | GZMB (+CD8A/B, CCL5) | "tumour-reactive exhausted T (TEX)" |
| T CD8+/GZMK+ | GZMK | pre-effector |
| T CD8+/ISG15+ | ISG15 | IFN-primed |
| T CD4+/IL7R+ | IL7R | CD4 T cells |
| Tfh CXCL13+ | CXCL13 | T follicular helper |
| Treg FOXP3+ | FOXP3 | regulatory T |
| NK KLRD1+ | KLRD1, GNLY, NKG7 | NK |
| B germinal RGS13+ / B mem BANK1 / B naive IGHM+ | RGS13 / BANK1 / IGHM | B subsets |
| Plasma JCHAIN+ | JCHAIN, MZB1, DERL3 | plasma |

- **How the CD8 states were named:** each state is named after one marker gene. The GZMB+ state is called TEX because it is tumour-enriched and early-stage-enriched (p.6), not because of an explicit exhaustion gene panel.
- **[obs] ST6 marker check (500 markers per cluster):**
  - The GZMB+ cluster does carry exhaustion genes: LAG3 rank 11, CXCL13 14, HAVCR2 23, PDCD1 35, TNFRSF9 37, ENTPD1 52, TOX 177.
  - TCF7 is not among the top 500 markers of any CD8 cluster. No Tpex (TCF7+PD-1+) state is resolved.
  - The "CD4+/IL7R+" cluster is led by SLC4A10, RORC, IL23R, LEF1 and TCF7. This suggests a mixed naive/MAIT-like/Th17-like bin (interpretation).
- **Mouse lymphoid** (p.10): the text gives 7 T, 2 B, 1 NK and 1 plasma state, including a "Pdcd1+ TEX" state. **[obs]** ST12/ST13 list 12 lymphoid clusters, including 3 B states (B Isg15+, B Mem Zbtb32+, B Naive Cd19+). The mouse CD8 states are Cd8+ Naive, Cd8+/Isg15+ and Tex Pdcd1+, with no Gzmb/Gzmk analogue.
- **Cross-species integrated lymphoid set:** 1,913,684 cells (Fig. 5e, p.10).

## 6. Abundance statistics (p.15, p.17)
- **Quantity tested:** per-sample proportion of each subpopulation within its parent lineage. Samples contributing 30 or fewer cells to that lineage are dropped.
- **Test:** two-sided weighted Welch t-test (`weights::wtd.t.test` v1.0.4, samedata = FALSE) with weights equal to the square root of cell number. Standard errors use the Kish effective n. Fold enrichment is the ratio of weighted means; the 95% CI comes from the delta method on the log scale. BH correction is applied within each lineage.
- **Groups compared:**
  - "Non-malignant" = adjacent tissue pooled with tumour-free donors.
  - Stage: I–II vs III–IV.
  - Response: responders vs non-responders, as annotated in the source papers.
- **Lymphoid n (ST8):** 1,405 tumour vs 372 non-malignant; 384 advanced vs 274 early; 30 non-responsive vs 78 responsive.
- **Code:** the authors' `subpopulationEnrichment.R` reproduces these numbers from the deposited metadata. This was verified by the parent task and cross-checked here (see `reproduction_targets.csv`).
- **Other analyses:**
  - TCGA CIBERSORTx deconvolution (S-mode; reference of 1,000 cells per subpopulation; 9,880 tumour + 740 adjacent samples, 31 cancer types) with survcomp Cox models pooled by inverse variance (ST9).
  - CellChat v1.5.0 and NicheNet v2.0.4 on 100k-cell downsamples with at least 100 cells per subpopulation. These link CD8+GZMB+ IFNγ signalling to ISG15+ iCAFs.
  - SCENIC and scMetabolism (results shown for stromal compartments, ED Fig. 5).

## 7. Software versions stated
R 4.2.2 · Seurat 4.9.9.9050 · biomaRt 2.56 · inferCNV 1.14.2 · Scrublet (default) · BPCells · Harmony/scVI/FastMNN (versions not given) · SingleR · scATOMIC · scIB · weights 1.0.4 · NicheNet 2.0.4 · CellChat 1.5.0 · CIBERSORTx · survcomp · TCGAbiolinks ("v3.18" as printed) · DESeq2 1.38.4 · TopHat 2.0.13 · EnhancedVolcano 1.13.2 · NiCo 1.1.0.

## 8. Limitations
**Stated by the authors:**
- No ambient-RNA correction.
- Any single integration is stochastic, which motivated the union-of-three pooling.
- Epithelial and tumour cells were not analysed.
- Nerve cells were dropped downstream because they are rare.
- The in vitro CAF work uses one donor isolate.
- Mouse has no CXCL8 orthologue.

**[obs] For Stage 1 discussion:**
- CD8 states are defined by single marker genes, with no Tpex/TCF7 axis and no TOX-based split.
- "TEX" is assigned to the GZMB+ cluster from abundance patterns.
- Cluster resolutions are not reported.
- The legends disagree with the main text and tables:
  - SI Fig. 10 legend says "thirteen" lymphoid populations, but the figure shows 11.
  - SI Fig. 14 legend says "seven T-cell subpopulations", while the text has 6 T-cell states.
  - The mouse lymphoid count is 11 in the text but 12 in ST12/ST13.
- The PDF text layer of Fig. 2 labels the IL7R state "T CD8+ IL7R+", while ST7 says CD4.
- The response comparison pools 108 samples across cancers and therapies, with response labels taken from heterogeneous source definitions.
