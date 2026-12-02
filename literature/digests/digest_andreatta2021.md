# Methods digest — Andreatta et al. 2021, *Nat Commun* (ProjecTILs)

**Interpretation of T cell states from single-cell transcriptomics data using reference atlases.** Andreatta M, Corria-Osorio J, Müller S, Cubas R, Coukos G, Carmona SJ. *Nat Commun* 12, 2965 (2021). doi:10.1038/s41467-021-23324-4. Open access under CC BY 4.0. Page refs are PDF pages of `andreatta2021_projectils.pdf`. Supplementary files obtained from the Nature page: Supplementary Information (16 pp), Peer Review File, Supplementary Data 1 (xlsx), Reporting Summary and Source Data (xlsx; per-panel values quoted below).

## 1. Data sources and accessions (p.17)
- **Mouse TIL reference:** GSE124691, GSE116390, GSE121478, GSE86028 and E-MTAB-7919, plus new MC38 tumour-draining lymph node T cells (E-MTAB-9274; 10x 5′ + VDJ, CellRanger 2.2.0, GRCm38).
- **LCMV CD8 reference:** wild-type P14 cells from GSE131535, GSE134139 and GSE119943.
- **Projection examples:** GSE122713 (Miller OVA-tetramer+), GSE121478 (Ekiz miR-155 KO), GSE137015 (Wei Regnase-1 KO), GSE134139 (LaFleur Ptpn2 KO), GSE119943 (Yao Tox KO), GSE137007 (Kanev CD4 depletion) and PRJEB36998 (Sandu, multi-tissue).
- **Human:**
  - GSE123139 (Li melanoma)
  - GSE123813 (Yost BCC)
  - GSE120575 (Sade-Feldman melanoma ICB)
  - GSE115978 (Jerby-Arnon)
  - GSE114727 (Azizi breast)
  - Nieto et al. liver/lung/CRC (Zenodo 10.5281/zenodo.4263972)
- **Atlases:** TIL atlas at figshare 10.6084/m9.figshare.12478571; LCMV atlas at 10.6084/m9.figshare.12489518.
- **Code:** github.com/carmonalab/ProjecTILs; release of record Zenodo 10.5281/zenodo.4601466; case studies in `ProjecTILs_CaseStudies`.

## 2. Reference construction (p.2–3, p.16)
- **Pre-filter:** TILPRED-1.0 keeps cells with T-cell genes (Cd2, Cd3d/e/g, Cd4, Cd8a/b1) and drops cells with non-T genes (Spi1, Fcer1g, Csf1r, Cd19). Only pure αβ T cells are kept.
- **Integration with STACAS** (Seurat-anchor based, tolerant of subtypes missing from some datasets):
  - *TIL atlas:* 600 variable genes per dataset, excluding cycling, mitochondrial, ribosomal and non-coding genes and genes expressed in <0.1% or >90% of cells. 800 integration genes are taken from the intersection, prioritised by recurrence. Anchor-score threshold 0.8. Seurat `IntegrateData` with a custom guide tree that starts from the largest and most heterogeneous datasets.
  - *LCMV atlas:* 5 technical batches, 800 variable genes per batch, 200 integration genes, and the STACAS-suggested tree.
- **Clustering:** Seurat SNN. TIL: resolution 0.6, reduction UMAP, k.param 20. LCMV: resolution 0.4, reduction PCA, k.param 20.
- **Annotation:** manual, using (i) cluster-average marker expression, (ii) gradients over the UMAP and (iii) MAST enrichment, supported by TILPRED supervised calls.
- **Embeddings:** PCA (`prcomp`) and UMAP (R package `umap`) were recomputed outside Seurat so that both have a predict function for new data.

## 3. Reference states
**Mouse TIL atlas** (16,803 cells, 25 samples, 6 studies; B16 melanoma and MC38 colon tumours plus 4 dLN samples) has 9 states (p.2–3, Fig. 1):

| State | Defining features |
|---|---|
| CD8_NaiveLike | Tcf7+ Ccr7+, no cytotoxic or activation genes; naive plus central memory |
| CD8_EarlyActiv | Intermediate between naive-like and EM |
| CD8_EffectorMemory | Tcf7+ with granzymes (Gzmk highest); Pdcd1 low to intermediate |
| CD8_Tpex | Tcf7+ Pdcd1+ Ctla4+ Tox+; Havcr2-low, granzyme-low |
| CD8_Tex | Granzymes high, many inhibitory receptors (Pdcd1, Ctla4, Lag3, Tigit, Havcr2), Tox+ |
| CD4_NaiveLike | Tcf7+ Ccr7+ |
| Th1 | Ifngr1+ Fasl+ |
| Tfh | Cxcr5+ Tox+ Slamf6+ |
| Treg | Foxp3+ |

**LCMV virus-specific CD8 atlas** (README: about 7,000 P14 cells, 12 spleen samples) has 7 states: memory precursor, effector early, effector intermediate, effector cycling, SLEC, Tpex and Tex (p.7).

**Human CD8 TIL atlas v1.** This is *not in the 2021 paper*; it was released later by the same group.
- **Source and licence:** figshare 10.6084/m9.figshare.23608308, CC BY 4.0, file `CD8T_human_ref_v1.rds` (257.8 MB).
- **Size:** README gives 11,021 cells from 20 samples and 7 tumour types.
- **States** (from the construction repo `carmonalab/CD8_human_TIL_atlas_construction`, `3-Clustering_annotation.Rmd`): **CD8.NaiveLike, CD8.CM, CD8.EM, CD8.TEMRA, CD8.TPEX, CD8.TEX and CD8.MAIT.**
- **Construction:**
  - Input is N. Borcherding's "utility" collection.
  - CD8 cells were gated with scGate. Cycling and ISG+ cells were removed with UCell, so there is **no ISG state**.
  - Integration used semi-supervised STACAS with scGate classes as priors.
  - QC (`1-QC_CD8_atlas.Rmd`): samples need more than 500 cells; at most 5,000 cells per sample; 300–5,000 genes and 500–20,000 UMIs per cell; `n_selected_datasets = 20`.
  - UMAP: 50 PCs, min.dist 0.3, 30 neighbours, cosine metric.
- **Related reference:** the README describes a human CD4 TIL atlas built from the Zheng 2021 collection.

## 4. Projection and classification algorithm (p.3–5, p.16)
1. Normalise the query if it is raw: log(1 + 10,000·x/S), natural log.
2. Remove non-T cells with TILPRED (optional).
3. Align the query to the reference with STACAS/Seurat anchors on the genes shared between the reference's variable genes and the query. Only the query is corrected; **the reference space is never altered**.
4. Apply the reference's PCA rotation matrix to the corrected query, then the reference `umap` model's `predict` to obtain UMAP coordinates.
5. Classify with `cellstate.predict`: a nearest-neighbour majority vote over annotated reference cells in PCA or UMAP space.

Options and companion functions:
- "Direct" mode skips alignment, for very small queries.
- `human.ortho = TRUE` maps human genes to mouse orthologues (Ensembl BioMart release 101), so human data can be projected onto mouse atlases.
- 50 fastICA components on the reference support `find.discriminant.dimensions` (KS or t test, Bonferroni ×50) and `find.discriminant.genes`.

## 5. Benchmark and demonstration results (public data)
- **Cross-validation** (p.16–17): half the samples of each dataset were held out, the reduced map rebuilt, and the held-out cells projected back.
  - 90.0% land within 1 UMAP unit of their original position; 93.4% within 5 PCA units.
  - 91.6% receive the correct subtype.
  - ProjecTILs outperformed Azimuth/Seurat 4 and scmap. Source Data sheet "Supp figure 3d" covers 13 cross-validated subsets; the medians computed here are accuracy 0.920 / 0.800 / 0.689 and ARI 0.840 / 0.623 / 0.548 (ProjecTILs / Azimuth / scmap). The two-sided Wilcoxon signed-rank test is per the SI Fig. 3 legend.
- **Miller OVA-tetramer+ CD8 TILs:** 90.2% Tex, 4.4% Tpex, 3.9% EM (p.5). Source Data Fig. 2f: 90.205 / 4.404 / 3.872%, plus naive-like 0.911% and Treg 0.607%.
- **Ekiz miR-155 KO:** T cells were 16% of CD45+ cells in WT and 8% in KO; KO CD8 cells shift to naive-like (p.5–6). Source Data Fig. 3a: CD8_Tex 53.88% WT vs 5.29% KO; CD8_NaiveLike 11.04% vs 52.16%.
- **Wei Regnase-1 KO vs WT:** 3-fold enrichment of Tpex and 1.8-fold of Tex. Source Data Fig. 3e gives 3.024 and 1.719; the main text rounds 1.719 to "1.8". ICA 25 (Lag3/Klrc1 programme) is the top discriminant (KS statistic 0.612) (p.5–7).
- **LaFleur Ptpn2 KO (LCMV day 30):** Tex rises from about 20% of WT to more than 50% of KO cells (p.7). Source Data Fig. 4i: Tex 21.34% vs 49.89%; Tpex 69.05% vs 32.31%. **Yao Tox KO:** SLEC fraction rises at the expense of memory precursors and Tpex. Source Data Fig. 4l: SLEC 5.20% vs 22.21%; Tpex 13.96% vs 2.26%; memory precursors 14.31% vs 1.90%. **Kanev anti-CD4:** a shift from SLEC to Tpex.
- **Human-on-mouse projection:**
  - Li and Yost cohorts (30 patients).
  - A conservation meta-analysis of 132 biopsies from 10 studies across 7 cancer types: profiles cluster by subtype rather than by study or species (p < 3×10⁻⁶; 88 genes, 81 subtype-study combinations) (p.9, p.12, p.17).
  - Sade-Feldman (19 patients): TCF7-high subtypes enriched in responders are naive-like, not tumour-reactive (p.9).
  - Li cohort: tumour vs metastatic LN fold change is CD8_Tex 1.945 and CD8_Tpex 1.773 (Source Data Fig. 8b). Tumour composition is Tex 0.272 and Tpex 0.049 (Fig. 8a).
  - Clonotypes enriched in Tex/Tpex span the Tex, Tpex and EM states (p.13–14). This supports a model of EM → Tpex → Tex, with EM → Tex directly also possible (Fig. 9).

## 6. Limitations
**Stated by the authors** (p.15):
- CD4 and γδ T cells are under-represented or absent from the references.
- Mouse atlases serve as a scaffold until human atlases mature.
- Cell states are a continuum, and discrete labels simplify it.

**[obs] Benchmark hygiene:**
- The utility collection behind the human CD8 atlas includes **GSE179994 and GSE180268** (its `sample.directory.xlsx` lists 448 samples from 17 cohorts). The 20 samples actually used are recorded only in the atlas `.rds` metadata. Check `SampleLabel` before using ProjecTILs human labels on any held-out set.
- The human CD4 atlas derives from Zheng 2021, so its labels must not be scored against GSE156728.
- GSE123813 (Yost) is in both the ProjecTILs human demonstration and Januszyk's 190 studies.
