# Methods digest — Zheng et al. 2021, *Science*

**Pan-cancer single-cell landscape of tumor-infiltrating T cells.** Zheng L, Qin S, Si W, … Bu Z, Hu X, Ji J, Zhang Z. *Science* 374, eabe6474 (17 Dec 2021). doi:10.1126/science.abe6474. This is a subscription article (© The Authors, exclusive licensee AAAS), so the PDF must **not** be committed to the public repo; store it locally and cite it.

Page refs are PDF pages of `zheng2021_pancancer_tcells.pdf`. PDF p.1 is the one-page structured summary, and PDF p.2–12 are article pp.1–11.

**Supplementary materials (Materials & Methods, figs S1–S39, tables S1–S4) were NOT obtained.** science.org serves a bot-challenge page (HTTP 403) to scripted clients, and the paper has no PMC deposit (Europe PMC: PMID 34914499, not in PMC). The authors' Zenodo code archive (10.5281/zenodo.5461803, CC BY 4.0; `code.tar.gz`, md5 dea85c38… matches the record) was used instead to recover the clustering parameters. QC thresholds and per-dataset details that live only in the supplement are therefore marked "not recovered".

## 1. Data sources and accessions
- **Atlas:** 397,810 T cells from 316 donors and 21 cancer types; tumour, adjacent normal and blood (PDF p.2). 46.4% of cells were newly sequenced and the rest came from published datasets (table S1, not obtained).
- **New samples:** collected at Peking University Cancer Hospital. CD45+ live cells were FACS-sorted, run on 10x Chromium 5′ with V(D)J and sequenced on a HiSeq X Ten (PDF p.10–11).
- **Accessions** (PDF p.12): raw reads at GSA PRJCA001702; processed expression at **GEO GSE156728**; browser at cancer-pku.cn:3838/PanC_T; code and data at Zenodo 10.5281/zenodo.5461803.
- **Zenodo record file sizes** (from its API): `data.expression.tar.gz` 14.0 GB, `data.metaInfo.tar.gz` 60.5 MB, `data.tcr.tar.gz` 16.8 MB, `data.velo.tar.gz` 4.17 GB, `data.external.tar.gz` 5.21 GB, `code.tar.gz` 31.9 MB.
- **TCR:** 168,901 cells with at least one productive αβ pair, forming 92,533 clonotypes from 87 donors and 15 cancer types. 53.9% of these cells are clonal, giving 14,631 expanded clonotypes (PDF p.2). Assembled from 10x VDJ and Smart-seq2.

## 2. Preprocessing / QC (PDF p.11, Methods summary)
- **Quantification:** Cell Ranger 3.0 for expression and TCR.
- **Doublets:** Scrublet.
- **T/NK identification:** Seurat v3. CD3+CD8+CD4− and CD3+CD4+CD8− cells were separated by *computational gating* and processed separately.
- **Not recovered:** cell-level QC thresholds (supplement only).

## 3. Integration (PDF p.2, p.11; Zenodo code)
Three steps:
1. Per-dataset per-cell size-factor normalisation and per-gene z-scoring.
2. "Miniclusters", i.e. small within-dataset cell groups that reduce noise.
3. Harmony batch correction, followed by Seurat clustering into "metaclusters".

Integration quality was checked visually and quantitatively (figs S2E, S3E; not obtained).

**Parameters seen in the code:**
- The per-dataset Seurat pass (`scPip run.seurat3.basic.R`) uses `-d 15` and `--resolution 2` (`w.step0.00.run.CD8.sh`).
- The integrated CD8 gene list file is `int.CD8.S35.gene.G1500.tb`.
- Integrated CD8 clusters at `RNA_snn_res.2` (Seurat clusters C00–C35) were **manually merged** into 17 meta-clusters (`w.step0.01.ann.CD8.R`).
- The embedding used for plots is `harmony.umap`.

**Differential expression:** limma per dataset; effect sizes combined by weighted averaging across datasets (meta-analysis). GSEA v4.0.3.

## 4. CD8 taxonomy — 17 meta-clusters, each present in ≥80% of cancer types (PDF p.2–3)
| ID | Published label (Fig. 1F) | Zenodo code identifier |
|---|---|---|
| c01 | Tn | CD8.c01.Tn.MAL |
| c02 | IL7R+ Tm | CD8.c02.Tm.IL7R |
| c03 | uncharacterized | CD8.c03.Tm.RPS12 |
| c04 | ZNF683+CXCR6− Tm | CD8.c04.Tm.CD52 |
| c05 | GZMK+ early Tem | CD8.c05.Tem.CXCR5 |
| c06 | GZMK+ Tem | CD8.c06.Tem.GZMK |
| c07 | Temra | CD8.c07.Temra.CX3CR1 |
| c08 | KIR+EOMES+ NK-like | CD8.c08.Tk.TYROBP |
| c09 | KIR+TXK+ NK-like | CD8.c09.Tk.KIR2DL4 |
| c10 | ZNF683+CXCR6+ Trm | CD8.c10.Trm.ZNF683 |
| c11 | GZMK+ Tex | CD8.c11.Tex.PDCD1 |
| c12 | terminal Tex | CD8.c12.Tex.CXCL13 |
| c13 | OXPHOS− Tex | CD8.c13.Tex.myl12a |
| c14 | TCF7+ Tex | CD8.c14.Tex.TCF7 |
| c15 | ISG+ CD8+ T | CD8.c15.ISG.IFIT1 |
| c16 | Tc17 (MAIT and non-MAIT) | CD8.c16.MAIT.SLC4A10 |
| c17 | NME1+ T | CD8.c17.Tm.NME1 |

The code identifiers for c03, c04, c05, c08 and c13 differ from the Fig. 1F labels. The GEO metadata strings should be confirmed when GSE156728 is staged.

**CD4:** 24 meta-clusters, including 3 Tfh-related states (CXCR5+ pre-Tfh, IL21+ Tfh, IFNG+ Tfh/Th1) and 4 Treg states (TNFRSF9+ Treg is the dominant tumour Treg).

**Exhausted states** (PDF p.4):
- All four Tex states express TOX, TIGIT, CTLA4 and TNFRSF9.
- Terminal Tex adds ENTPD1, IFNG, GZMB, MYO1E and MYO7A.
- TCF7+ Tex is HAVCR2-low and LAG3-low, TCF7-high, and also carries CD200, GNG4, IGFBP4, IGFL2, CCR7 and SELL. This is the stem-like/progenitor-exhausted analogue.

**Tumour reactivity** ("pTRT") is inferred from tissue enrichment (odds ratio > 1.5), STARTRAC expansion (index > 0.1, P < 0.01), proliferation index > 0.05 and TCR sharing (Fig. 1F–G). It is not tested by antigen assays.

## 5. Exhaustion transition paths (PDF p.4–6, Fig. 2)
- **Methods:** diffusion map, RNA velocity, Monocle3, UMAP-graph inference and STARTRAC pairwise transition index (pTrans; > 0.1 counts as a high connection).
- **Global:** naïve cells branch to either Temra or Tex.
- **P1 (via Tem):** Tn → IL7R+ Tm → GZMK+ Tem/Tex → terminal Tex.
- **P2 (via Trm):** Tn → IL7R+ Tm → ZNF683+CXCR6+ Trm → terminal Tex.
- **Shared paths:** in 11 of the 12 cancer types with strong TCR sharing, terminal Tex connects to P1 or P2 metaclusters (PDF p.6).
- **Cancer-type-specific paths:** KIR+TXK+ NK-like → Tex (pancreatic); Tc17 → Tex (breast; IL26/IL17A/RORC+ Tex in ESCA, SCC, STAD); a CD8+FOXP3+ subset of terminal Tex (ovarian).
- **ISG+ state:** not an independent state but a mixture of Tem, Trm and other cells, linking P1/P2 cells before exhaustion.
- **TCF7+ Tex:** connects strongly to GZMK+ Tex and terminal Tex and to NME1+ T. It is interpreted as committed Tex with some stemness. Its relationship to NME1+ cells is unresolved because both populations are rare.
- **Universal Tex TFs:** effect size > 0.15, FDR < 0.01, in > 80% of cancer types. The top 10 are TOX, TOX2, RBPJ, ZBED2, PRDM1, VDR, IKZF4, BATF, STAT3 and IFI16.
- **SCENIC regulons targeting TOX:** NR5A2, ETV1 and ARID5B. SOX4 and FOXP3 regulons are proposed as new Tex regulators.

## 6. Cancer-type composition and immune typing (PDF p.8–9)
- **Terminal Tex:** median fraction of CD8 cells ranges from 26.64% in ESCA to 0.15% in multiple myeloma (ANOVA P = 0.00072, PVE 13.1%).
- **TNFRSF9+ Treg:** median above 10% in every cancer type (ANOVA P = 0.003, PVE 13.2%).
- **TCF7+ Tex:** highest median in HNSCC at 2.63%; up to 12.5% in some melanomas.
- **Associations:** TMB (cutoff 10) correlates only with Tfh/Th1 (FDR < 0.001, PVE > 26.3%). FAT1 mutation is associated with TNFRSF9+ Treg. BMI is associated with IL21+ Tfh (PVE > 20%).
- **Immune types:** tumours cluster into immune types C1–C8. C1 and C2 are Tex-high/Trm-low; C3–C8 are Tex-low/Trm-high and have better TCGA overall survival.
- **ICB cohorts:** in the Sade-Feldman melanoma ICB cohort, responders have less terminal Tex and more naïve T and Tc17. In the Hugo cohort, responders are enriched for Tex-low/Trm-high tumours (Fisher P = 0.025).

## 7. Software
Cell Ranger 3.0 · Scrublet · Seurat v3 (plus scPip/sscClust/sscVis wrappers in the code) · Harmony · limma · GSEA 4.0.3 · STARTRAC · diffusion map · scVelo RNA velocity · Monocle3 · SCENIC (pySCENIC script in the code) · NicheNet · UCSC Xena Toil pipeline for bulk RNA-seq.

## 8. Limitations
**Stated or implied by the authors:**
- TCF7+ Tex and NME1+ populations are scarce.
- The ISG+ state is a mixture.
- Tumour reactivity is inferred, not demonstrated.
- The newer regulators (SOX4, FOXP3) need validation.

**[obs]:**
- Data from multiple technologies are pooled (fig. S1, not obtained; the main text names 10x and Smart-seq2).
- TCR data cover only 87 of the 316 donors.
- Meta-clusters are manual merges of resolution-2 clusters.
- Supplementary QC thresholds were not available to this digest.
