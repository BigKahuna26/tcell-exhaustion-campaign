# Methods digest — Chung et al. 2026, *Nature*

**Atlas-guided discovery of transcription factors for T cell programming.** Chung HK, Liu C, Battu A, …
Hargreaves DC, Dotti G, Savoldo B, Thaxton JE, Milner JJ, Kaech SM, Wang W. *Nature* **651**, 1077 (26 March
2026). doi:10.1038/s41586-025-09989-7.

**Licence: CC BY 4.0.** The PDF carries the Springer Nature open-access statement, "This article is licensed
under a Creative Commons Attribution 4.0 International License", with (c) The Author(s) 2026. Figures, tables
and supplementary data may therefore be reused with attribution, which is why
`reference/chung_tf_reference.csv` (derived from Supplementary Tables 2-5) is committed to this public
repository. The PDF itself is not redistributed here.

Digest written from the 33-page PDF, md5 `0ead6a943f8788f3ea5031186bdd9db6`. Page references are PDF pages.
Everything below is paraphrased from the paper; points marked **[obs]** are this digest's own observations.

**Role in this campaign.** Chung is the model for **Stage 3**. The pre-registration
`benchmarks/STAGE3_PREREG.md` reuses Chung's statistical scaffold; the ground truth is
`reference/chung_tf_reference.csv`; the state-name mapping is `docs/nomenclature.md`.

## 1. What the paper did

Built a mouse CD8+ T cell multi-omics atlas, inferred transcription-factor (TF) *activity* (not expression)
per state with the Taiji pipeline, classified TFs by how many states they are selectively active in, focused
on the TEXterm-versus-TRM contrast, validated with in vivo Perturb-seq, and checked conservation in human
tumour CD8 T cells.

## 2. The atlas (Methods, p.12)

* **121 experiments** - 52 ATAC-seq and 69 RNA-seq datasets from ten studies including newly generated data,
  integrated into paired samples as Taiji input.
* **Nine CD8+ T cell states.** Acute LCMV-Armstrong: **naive, TE** (terminal effector), **MP** (memory
  precursor), **TEM, TCM, TRM**. Chronic LCMV-Clone 13: **TEXprog** (progenitor of exhaustion), **TEXeff**
  (effector-like exhaustion), **TEXterm** (terminal exhaustion).
* States were defined by surface-marker sorting gates plus LCMV tetramers - IL7R, KLRG1, PD1, SLAMF6, CD101,
  Tim3, CD69, CD103, H2-Db GP33-41 and GP276-286 tetramers, or P14 congenic markers. **[obs]** These are
  protein-level sort gates, not transcriptional clusters; see `docs/nomenclature.md` section 1.

## 3. Taiji: how TF activity is obtained (p.2, Methods p.12)

Taiji builds a weighted, directed gene regulatory network per sample. Node weight is proportional to gene
expression. Edge weight combines three things: **predicted TF-to-target binding affinity, chromatin
accessibility at the target locus, and the expression of both TF and target**. A **personalised PageRank**
over that network gives each TF an activity score that reflects its influence across upstream regulators,
downstream targets and feedback loops - not merely its own mRNA level.

Implementation details that matter for any re-implementation:

* Taiji v2.0; Epitensor for predicted chromatin interactions; motifs from CIS-BP.
* **695 TF genes** had binding sites centred on ATAC-seq peak summits and so entered the network.
* Average network: 15,845 nodes and 1,325,694 edges, of which 695 (4.38%) are TF nodes. On average each TF
  regulated 1,907 genes and each gene was regulated by 22 TFs.

**Why this campaign does not run Taiji.** Taiji needs matched ATAC. The Januszyk atlas is scRNA-only and four
of Chung's six paired human datasets sit behind EGA controlled access. `benchmarks/STAGE3_PREREG.md` section 2
states the substitution: SCENIC regulons plus personalised PageRank, so that the activity matrix `A` and the
TF-to-target weight matrix `W` are structurally analogous to Taiji's. Everything in sections 4-6 below is
downstream of `A` and `W` and transfers unchanged.

## 4. TF classes and counts (Fig. 1, Methods p.12)

The classification is two rounds of unpaired t-tests on PageRank scores, log-normality assumed (Shapiro-Wilk
showed about 90% of samples log-normal), with **P < 0.05 and |log2FC| > 0.5** at both rounds.

**Round 1 - target state versus all other states.**

| class | n | definition |
|---|---|---|
| universal TFs | 54 | mean PageRank in the top 10% across all nine states and coefficient of variation < 0.5; excluded from the state-specific analysis |
| state-specific TFs | 255 | passed the cut-off for at least one state (the remaining 641 TFs were the candidate pool) |
| **single-state TFs** | **136** | exclusive to exactly one of the nine states (Fig. 1d) |
| **multi-state TFs** | **173** | selectively active in more than one state (Fig. 1e) |

Single-state TFs per state: TEXprog 19, MP 18, TRM 17, TE 15, TCM 15, Naive 14, TEXeff 13, TEM 13,
**TEXterm 12**. New calls included Hoxa7 (naive), Snai1 (TRM), Hey1 (TEXprog), Sox8 (TEXeff), and Zscan20 and
Jdp2 (TEXterm). Multi-state examples: Tcf7 and Tbx21; Vax2, Batf, Irf8 and Stat1 were enriched across the
exhaustion states; Egr2, Crem and Prdm1 are shared by TEXterm and TRM, which share more TFs than any other
pair of states.

**Round 2 - TEXterm versus TRM only.** Of the 255 state-specific TFs, 84 appeared in TEXterm or TRM. A second
unpaired t-test restricted to those two states, same cut-offs, split them:

| class | n | note |
|---|---|---|
| **TEXterm single-taskers** | **34** | includes Zscan20, Jdp2, Zfp324, Zfp143, Zbtb49, Arid3a |
| **TRM single-taskers** | **20** | includes Fosb, Zfp692, Atf4, Pbx4, Junb, Klf6 |
| **TEXterm/TRM multi-taskers** | **30** | the 84 that did not pass; includes Nr4a2, Bhlhe40, Prdm1 (known) and Hic1, Gfi1 (new) |

**The two TEXterm counts are different analyses and must not be conflated.** Fig. 1d's **12** are TFs
exclusive to TEXterm across all nine states; Fig. 1f's **34** come from the second-round TEXterm-vs-TRM test.
`benchmarks/STAGE3_PREREG.md` section 4 repeats this warning; criterion C1 uses the 34.

Chung's own caveat (p.2): there is no absolute threshold for cell-state specificity and misclassification is
expected - Eomes is called a TEXterm single-state TF here although it also functions in effector, TEM, TCM and
TRM differentiation.

## 5. The TEXterm/TRM contrast

TEXterm and TRM are transcriptionally similar but functionally opposed: TEXterm is dysfunctional, TRM is
protective. The therapeutic logic of the paper is to engineer cells away from exhaustion **without**
suppressing TRM formation, which requires TFs that are selective for one and not the other - hence the
second-round test. This is the contrast behind criterion **C3** (AUROC separating the 34 TEXterm
single-taskers from the 20 TRM single-taskers).

**TF-TF network and communities** (Fig. 2, Methods p.12). Relevant TF sets per context were built by
combining state-important and single-state TFs: **159 TFs for TEXterm, 170 for TRM**. Sample networks were
averaged per TF-regulatee pair; regulatees with s.d. <= 1 across TFs were dropped; a TF-TF Spearman
correlation matrix over shared regulatees was turned into a graphical model with the R package `huge`
(graphical lasso, shrunken ECDF estimator), lambda = 0.052, chosen at a local minimum of the sparsity-lambda
curve giving about 15% of TF pairs connected. **Null control: shuffling TF-regulatee edge weights yielded
zero interactions** - the model for criterion **C2**. Communities were found with Leiden (modularity
objective, resolution 0.9), giving **five communities per context**, laid out with Fruchterman-Reingold.
Pathway enrichment used clusterProfiler v4.0.5 over GO, KEGG and MSigDB (H, C5, C6, C7). Communities carried
distinct biology: TRM community-1 controlled RNA metabolism, TEXterm community-3 was linked to apoptosis.

**TF waves** (Extended Data Fig. 3): PCA on the normalised PageRank matrix (first 10 PCs, >70% variance),
k-means clustering, Silhouette analysis over five distance metrics selecting Pearson correlation, giving
**seven dynamic activity patterns**.

## 6. In vivo Perturb-seq design (Fig. 3, Methods p.14)

Criterion **C7** of `benchmarks/STAGE3_PREREG.md` points at this design: a shortlist materially larger than
it is not actionable.

* **19 TF genes targeted**: 12 TEXterm single-state TFs + 7 TEXterm/TRM multi-state TFs. Of the TEXterm set,
  one was a known TF (Nfatc1) and 11 were not previously linked to TEXterm differentiation. The multi-state
  set carried two positive controls (Nr4a2, Prdm1) and five unvalidated TFs (Nfil3, Hic1, Gfi1, Ikzf3, Stat3).
* **4 gRNAs per target, distributed over 2 dual-guide retroviral constructs** (MSCV-hU6-mU6-SV40-EGFP),
  plus two scramble-gRNA control vectors. Library: **40 dual-gRNA vectors, 76 TF-gRNAs and 4 gScramble
  controls**. **[obs]** The Methods sentence says the curated gene list contained 21 TF genes and an
  80-oligonucleotide pool targeting 19 TF genes plus four scramble guides; the main text consistently says 19
  targets. Use 19.
* Cas9+ P14 CD8 T cells transduced (20-30% efficiency; 50% of the viral mix was non-targeting control),
  5e4 cells transferred into Cas9+ recipients infected with LCMV-Clone 13 (25 mice, 5 biological replicates)
  or LCMV-Armstrong (10 mice, 3 replicates). Hashtag-labelled per replicate. Harvest days 18-23 to limit gRNA
  barcode silencing. 10x Chromium 5-prime with CRISPR feature barcoding.
* **17,257 cells with unique gRNA expression (Clone 13)**; 15,211 cells (Armstrong).
* Result: four UMAP clusters (TEXprog, TEXeff, TEXterm, cycling). Most of the 19 KOs reduced TEXterm
  frequency. Hic1, Stat3, Prdm1 and Ikzf3 KO reduced TEXterm differentiation by roughly 90%; **Zfp324 78%,
  Zscan20 54%, Jdp2 43%**; Etv5, Arid3a, Zfp410, Foxd2 and Prdm4 gave 25-40% reductions, some not significant.

Downstream: Zscan20-KO and Jdp2-KO improved tumour control in B16-GP33 melanoma and synergised with anti-PD1,
without interfering with TRM formation; Hic1 and Gfi1 KO reduced TRM. In human PBMC CD8 T cells chronically
stimulated with anti-CD3/CD28 for 18 days, ZSCAN20 or JDP2 knockout raised CCR7 and lowered LAG3, PD1 and
TIM3, with higher effector cytokine production.

## 7. Human conservation - the number Stage 3 is scored against

Chung mapped the mouse TF sets onto a curated human pan-cancer CD8 atlas of six tumour types (GBM, HNSCC,
BCC, HCC, RCC, ccRCC) using scTaiji on paired scRNA + scATAC data.

| measure | result |
|---|---|
| **TEXterm single-taskers conserved by TF activity** | **19 of 34** |
| **TEXterm single-taskers conserved by mRNA expression** (15 tumour types) | **24 of 34**, including ZSCAN20 and JDP2 |
| TEXterm/TRM multi-taskers with similar human activity profiles | 22 of 30 |
| TRM-specific TFs enriched in the human TRM cluster | NR4A1, KLF6, FOSB named |

**ZSCAN20 could not be assessed by Taiji activity at all** because it has no known DNA-binding motif; its
relevance was supported only by comparative RNA profiling. `benchmarks/STAGE3_PREREG.md` section 7 keeps
ZSCAN20 in the C1 denominator deliberately - the ceiling is 33/34, not 34/34, for any motif-dependent method.

**Already reproduced on this machine** (pre-hackathon, recorded in the Stage 3 pre-registration): Chung's
expression-conservation result reproduces exactly - 24 of 34 TEXterm single-taskers higher in TEX than TRM on
the GSE156728 development split, matching the paper's 24/34. Note that GSE156728 is already a Stage 2
benchmark dataset, so running C1 there is reproduction, not discovery; Januszyk is the novel substrate.

## 8. Ground-truth table shipped with this repository

`reference/chung_tf_reference.csv` - 309 TFs (136 single-state + 173 multi-state), human orthologs resolved
via Ensembl Compara. Columns: `tf_mouse`, `tf_human`, `human_ensembl`, `ortholog_evidence`, `class`,
`states_active`, `texterm_singletasker`, `trm_singletasker`, `texterm_trm_multitasker`, `tex_community`,
`trm_community`, `perturbseq_cl13`, `perturbseq_arm`. Ortholog evidence: 293 one-to-one, 7 one-to-many,
6 symbol-match without a Compara call, 3 with no human ortholog.

**Ortholog hazard.** Uppercasing mouse symbols misses 40 of 306 mapped genes (13%), including Zfp523 ->
**ZNF76** and Zfp324 -> ZNF324/ZNF324B. Use the `tf_human` column, never a string transform. The three with
no human ortholog (Zfp300, Zscan26, Zscan4f) are excluded from denominators.

The table contains **no benchmark answers** - it is published mouse TF supplementary data, not cell labels -
which is why it is safe in a public repository alongside a sealed Stage 2 benchmark.

## 9. Data and code availability as stated by the paper

Mouse multi-omics sources, accessions, infection conditions and sorting gates: Supplementary Table 1 and
Extended Data Fig. 1e. TF classification: Supplementary Tables 2 (single/multi-state) and 3 (TEXterm vs TRM).
TF communities: Supplementary Table 5. Perturb-seq library and guides: Supplementary Tables 5-6. Four of the
six paired human scRNA+scATAC datasets are deposited at the European Genome-phenome Archive under
`EGAS00001006141` (controlled access, data-access-committee approval required) and are therefore **out of
scope for this campaign**, which is restricted to published open data.
