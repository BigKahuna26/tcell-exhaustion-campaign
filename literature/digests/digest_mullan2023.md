# Methods digest — Mullan et al. 2023, *Front Immunol* (review)

**Current annotation strategies for T cell phenotyping of single-cell RNA-seq data.** Mullan KA, de Vrij N, Valkiers S, Meysman P. *Front Immunol* 14:1306169 (published 21 Dec 2023). doi:10.3389/fimmu.2023.1306169. Open access under CC BY. 10 PDF pages; page refs are PDF pages of `mullan2023_tcell_annotation.pdf`. This is a narrative review with no new benchmark. Its value for the campaign is the **taxonomy of annotation approaches** and the **list of gaps**, which define what a Stage 2 annotation agent must do better than off-the-shelf tools.

## 1. Tool taxonomy (Table 1, p.3; text p.2–3)
| Strategy | How it labels | Automation | Example tools named | Pros / cons given |
|---|---|---|---|---|
| Cluster-based | Expert labels clusters from DE marker genes | No | Seurat clustering | Transparent; subjective, needs expertise, sensitive to sparsity and to the chosen resolution |
| Marker-gene-based | Maps clusters from a small marker set | Yes | Garnett | Little prior knowledge needed; batch-biased; quality depends on closeness to the training data |
| Gating-based | Hierarchical marker gates, like flow cytometry; kNN smoothing fills dropouts | Partly | **scGate** | Transparent and tailorable; new gating models need expert knowledge |
| Gene-set-based | Classifier trained on a large set of expression markers from curated atlases | Yes | **CellTypist**, clustifyr | Harmonises definitions across studies; opaque; batch-biased |
| Reference-based / label transfer | Map the query into a reference embedding and transfer labels | Yes | Azimuth, Symphony, scArches | Reuses existing annotations; cannot capture "new effects"; needs a similar reference |

**By machine-learning type** (p.2):
- *Unsupervised:* clustering and kNN, then manual labelling.
- *Supervised:* SingleR, Garnett, CellTypist.
- *Semi-supervised:* SCINA (consensus marker lists) and scGate (hierarchical gates with user-supplied markers).
- *Multiple sources:* scTriangulate combines several annotation sources.

**T-cell-specific tools covered in depth** (Tables 2–5): scGate, CellTypist and BioTuring Talk2Data, whose markers are undisclosed ("ND"), compared against flow-cytometry panels and the literature.
- **ProjecTILs** is mentioned only briefly. **[obs]** The review says ProjecTILs grew out of scGate's gating strategies (p.2), but its own reference list dates ProjecTILs to *Nat Commun* 2021 (ref. 23) and scGate to *Bioinformatics* 2022 (ref. 15).
- **STACAS is not discussed** in this review. Its role is documented in the ProjecTILs digest.
- **TCR-aware annotation** is argued for rather than benchmarked. Paired scTCR-seq is needed for MAIT and type I NKT cells (semi-invariant chains: TRAV1-2 with TRAJ33/12/23; TRAV10-TRAJ18 with TRBV25) and for innate γδ T cells, and helps separate expanded from bystander clones (p.7–8). The authors' STEGO.R pipeline was used for their Fig. 1.

## 2. Marker sets relevant to CD8 exhaustion (Tables 3 and 5, p.5–6)
- **scGate "CTL":** HAVCR2, LAYN, LAG3, GZMB, ENTPD1. **[obs]** This is effectively an exhausted/tumour-reactive signature.
- **scGate precursor-exhausted:** XCL1, XCL2, TOX, GNG4, CD200.
- **scGate naive:** LEF1, CCR7, TCF7, SELL, with TOX− and CXCL13−.
- **scGate Tem:** GZMK, CXCR3. **scGate TEMRA:** FCGR3A, CX3CR1, FGFBP2. **scGate Trm:** ZNF683, ITGAE.
- **CellTypist:** CD8αα (ZNF683, GNG4, PDCD1); Tem/Trm CTL (GZMK, CD8A, CCL5).
- **Exhaustion panels from the literature** (Table 5):
  - PDCD1 alone.
  - TIGIT/LAG3/PDCD1.
  - TF panel: TOX, NR4A, T-bet, EOMES, NFAT, IRF4, BATF.
  - A single-cell top-marker list: HAVCR2, PDCD1, LAYN, TOX, ITGAE, CTLA4, LAG3, ENTPD1, TIGIT, CXCL13.
- **Proliferation:** MKI67, TOP2A, TYMS and others.

## 3. Gaps identified (p.4–9)
1. **Functional states are missing** from automated models. Activation (CD69, CD25, CD38/HLA-DR), exhaustion (PD-1, TIGIT, LAG3, TIM-3) and senescence (CD57, KLRG1) are absent; only cycling markers are included. Exhaustion is a functional state that needs several markers *and* loss of effector function. A single marker such as PD-1 can indicate activation, a transition, or exhaustion.
2. **Missing helper subsets:** Th2, Th9 and Th22 are absent or undisclosed, because their defining cytokines and TFs are poorly captured at the RNA level.
3. **γδ T cells** are poorly resolved. Innate and adaptive-like γδ subsets are not separated, and CD8+ γδ cells may be indistinguishable from CD8+ αβ cells by expression.
4. **MAIT and NKT cells** cannot be separated from other T cells by expression alone; the TCR layer is required.
5. **Sparsity and low abundance of CD4 transcript.** In GSE145370 (14 oesophageal samples, about 108,000 cells), CD4 is sparser than CD8A/B. CD4+ cells (including FOXP3+ Tregs) then fall into double-negative bins (Fig. 1, p.7).
6. **Naive vs central memory cannot be separated by RNA.** This depends on CD45RA/RO isoforms, which need CITE-seq or long-read sequencing. Graded protein levels such as CD127-low do not translate to binary RNA calls.
7. **Marker sets are inconsistent across tools.** This makes results hard to reproduce. The authors call for a central public repository of curated markers (protein, bulk RNA, and sc+TCR+protein data).
8. **Two-step annotation is recommended:** automated labelling followed by expert review (p.3).

## 4. Implications for the benchmark design (interpretation, not from the review)
- Marker-defined "independent labels" (for example scGate gates) share genes with marker-based methods. The scorer should weight label sources that are orthogonal to the method under test, such as TCR clonality, protein data, or held-out authors' labels.
- Tpex vs memory/effector discrimination is exactly the functional-state gap the review identifies. Criteria should include TCF7/XCL1/GNG4/CD200-type evidence and should not rely on PDCD1 alone.
- Methods should report MAIT handling, since Januszyk's CD4+/IL7R+ bin and Zheng's c16 both contain MAIT/Tc17 cells.
