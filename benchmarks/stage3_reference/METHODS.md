# METHODS — Stage 3 reference TF-discovery pipeline

Frozen baseline published alongside the three Stage 2 baselines. Hackathon
agents must beat or extend it. **This is a baseline, not a solution.**

Implementation: `stage3_reference_pipeline.py` (runnable end to end,
parameterised by input `.h5ad` and label column). Spec: `STAGE3_PREREG.md`.
Ground truth: `chung_tf_reference.csv` (309 TFs from Chung et al. 2026,
Nature 651:1077, human orthologs via Ensembl Compara).

---

## 1. What the pipeline does

| step | operation | parameters |
|---|---|---|
| 1 | load `.h5ad`, optional split restriction | `--split-col`, `--split-value` |
| 2 | map author labels onto Chung's state axis | `LABEL_MAPS` in the script |
| 3 | pseudo-sample = donor x state, minimum size | `--min-cells-per-sample 20` |
| 4 | gene filter, then union the ground-truth TFs and the receptor panel back in | `--min-cell-frac 0.01` |
| 5 | GRNBoost2 (`grnboost_local.grnboost2_local`, unmodified) | `seed=666`, `--grn-max-cells` |
| 6 | `modules_from_adjacencies` (pySCENIC defaults) | - |
| 7 | `prune2df` against two hg38 cisTarget rankings | `client_or_address="custom_multiprocessing"` |
| 8 | regulons assembled from the pruned table | `>=10 targets` |
| 9 | AUCell per cell, averaged per pseudo-sample | all retained cells |
| 10 | Chung's two-round statistics | `P<0.05`, `log2FC>0.5` |
| 11 | TF-TF graphical-lasso network + Leiden | target density 0.15, resolution 0.9 |
| 12 | TF -> receptor edges over the frozen 31-gene panel | minimal, criterion C6 |
| 13 | criteria C1-C5, C7 shortlist | `--n-perm 100` |

### State mapping, GSE156728 (Zheng 2021), 17 CD8 meta-clusters -> 6 Chung categories

`naive` = c01; `TM` = c02, c03, c04, c17; `TEM` = c05, c06, c07;
`TK` = c08, c09; `TRM` = c10; `TEX` = c11, c12, c13, c14.
`c15.ISG.IFIT1` and `c16.MAIT.SLC4A10` are **excluded**, as Chung excluded ISG
and MAIT. c07 (Temra) is placed in TEM; this is a judgement call and is the
only cluster whose assignment is genuinely arguable.

---

## 2. Deviations from Chung et al. 2026

Every item here is a difference between what Chung did and what this pipeline
does. Nothing in this list is hidden in the code.

**D1 - No accessibility layer; SCENIC instead of Taiji.** Taiji edge weights
combine motif affinity at ATAC summits, accessibility, and expression. The
substrate here is scRNA-only and Chung's paired human datasets are EGA
controlled-access. Regulon membership therefore rests on motif enrichment over
co-expression, not observed binding. (Stated in advance: `STAGE3_PREREG.md`
sections 2 and 7.)

**D2 - Activity is AUCell, not personalised PageRank.** `STAGE3_PREREG.md`
section 2 describes the reference implementation as using "personalised
PageRank over the resulting regulon network so that `A` is structurally
analogous to Taiji's PageRank score rather than merely a module score". The
build instruction for this baseline specified the AUCell chain
(`GRNBoost2 -> modules_from_adjacencies -> prune2df -> regulons -> AUCell`),
and that is what is implemented. **This is a real discrepancy with the
pre-registration text and is the single largest open extension point in the
baseline.** AUCell AUC values occupy a far narrower dynamic range than
PageRank scores, which interacts badly with Chung's absolute `log2FC>0.5`
cutoff (see D8 and the results note on `n_universal_tfs`).

**D3 - Regulons assembled from the pruned table, not `df2regulons`.**
`df2regulons` stalls (>35 min on 2,350 rows, `STAGE3_PREREG.md` section 8
note 4). Targets are unioned per TF across motifs, the maximum weight is kept,
self-edges are dropped, and regulons with fewer than 10 targets are discarded.

**D4 - Round 2 is not nested inside round 1.** Chung's Fig 1f reports 34
TEXterm single-taskers while Fig 1d reports 12 TEXterm-exclusive single-state
TFs. 34 > 12, so the second-round TEXterm-vs-TRM test cannot have been
restricted to round-1 TEXterm calls. Round 2 here runs over every
non-universal TF that has a regulon. Restricting it to round-1 calls was tried
first and is degenerate on this data: round 1 returns **zero** TRM calls, which
would make TRM single-taskers unreachable by construction.

**D5 - TF-TF network is built on the GRNBoost2 adjacency matrix.** Chung
averaged Taiji edge weights per TF-regulatee pair *across samples*; there is
one network here, so `aggfunc="mean"` only collapses duplicate `(TF, target)`
rows. The matrix is restricted to TFs that survived motif pruning (i.e. have a
regulon) but uses all of their GRNBoost2 targets, because the pruned regulon
matrix is ~1% dense and its Spearman correlations are indistinguishable from a
shuffled null.

**D6 - The `sd <= 1` regulatee filter is applied in rank-equivalent form.**
Taiji weights are PageRank-propagated and dense; GRNBoost2 importances are
per-target feature importances in [0, 1]. The literal cut removes **100%** of
regulatees (the count under the literal rule is recorded in the results JSON as
`network_regulatees_kept_literal_sd_gt_1`). The filter used drops regulatees at
or below the median across-TF standard deviation, preserving the intent
("discard regulatees whose edge weights barely vary between TFs") without the
scale assumption.

**D7 - Nonparanormal transform replicated, then Spearman, then PSD
projection.** R `huge`'s default `npn.func="shrinkage"` is reproduced exactly:
column ranks -> `qnorm(rank/(n+1))` -> divide by the sd of the first column.
Correlation is Spearman, per Chung's wording. A Spearman matrix of transformed
data need not be positive semi-definite, so eigenvalues below 1e-4 are clipped
and the matrix is re-scaled to unit diagonal before `sklearn.covariance.
graphical_lasso`. Whether the projection fired is recorded.

**D8 - Chung's absolute cutoffs are kept verbatim** (`P<0.05` uncorrected,
`log2FC>0.5`, universal = mean activity in the top 10% **and** CV < 0.5). They
were calibrated on Taiji PageRank dynamics. On AUCell activity they are
conservative, and the universal-TF rule in particular absorbs a larger share of
the top-activity TFs than it would on PageRank scores. No cutoff was tuned.

**D9 - C2 permutes labels at the statistics stage.** The activity matrix is
held fixed and the pseudo-sample state vector is permuted; SCENIC is not re-run
100 times. The pre-registration asks for ">= 100 permutations" of "the
identical procedure on state-permuted labels"; re-running GRNBoost2 per
permutation is not affordable and would not change what the null measures.

**D10 - C3 is reported twice.** `auroc_fixed_denominator` honours the frozen
34/20 denominators by giving TFs without a regulon the neutral score 0;
`auroc_covered` uses only TFs the method actually scored. The former is the
headline, because the pre-registration forbids changing denominators.

**D11 - C4 and C5 thresholds are pre-specified here, not by Chung.** C4
"majority" = `floor(n_tumour_types/2)+1` held-out folds. C5 = 100 donor
bootstraps, a call survives if it is re-called in >= 80% of usable replicates.

**D12 - Pathway enrichment libraries.** gseapy/Enrichr with
`GO_Biological_Process_2023`, `KEGG_2021_Human`, `MSigDB_Hallmark_2020`,
`MSigDB_Oncogenic_Signatures`. Chung used GO/KEGG/MSigDB H, C5, C6, C7.
MSigDB C7 (immunologic signatures) has no Enrichr library, and C5 is covered
only through GO_BP. Significance: Benjamini-Hochberg q < 0.05.

**D13 - Raw counts throughout.** GRNBoost2 and AUCell both consume raw counts,
per the SCENIC protocol. AUCell is rank-based within a cell, so per-cell
normalisation would not change it. Receptor pseudobulk is log2(CPM+1).

---

## 3. Deviations from the task brief / environment

**E1 - pySCENIC was not installed.** The brief stated that the `scenic` conda
environment already held pySCENIC 0.12.1. It did not (nor `ctxcore` or
`arboreto`, in any environment on this machine). Installed with
`--no-deps`: `pyscenic==0.12.1`, `ctxcore==0.2.0`, `arboreto==0.1.6`,
`frozendict`, `boltons`, `dill`, `attrs`, and `setuptools==80.10.2`
(`ctxcore` imports `pkg_resources`, removed in setuptools 81; the environment
had 84.2.1). `gseapy==1.3.2` added.

**E2 - `multiprocessing_on_dill` is shimmed.** `pyscenic.prune` imports
`multiprocessing_on_dill.connection.Pipe` and
`multiprocessing_on_dill.context.Process`. That package is sdist-only on PyPI
and the in-sandbox fetch fails TLS verification, so `scenic_shims/
multiprocessing_on_dill/` re-exports the standard-library equivalents bound to
a **fork** context (the start method the upstream package assumes; macOS
defaults to spawn). `prune2df` with `client_or_address="custom_multiprocessing"`
runs correctly under it. This shim is a prerequisite for running the pipeline
and ships with it.

**E3 - GRN inference uses a cell subsample; scoring does not.** GRNBoost2 cost
is linear in cells: 6,958 cells x 10,745 genes x 1,171 TFs took 24 min on 14
cores, so the full development split would be ~4 h for GRN alone. Regulons are
therefore inferred from a state-stratified subsample (`--grn-max-cells`), while
AUCell and every statistic use **all** retained cells. Per-run values are in
`results.json` as `grn_cells` and `aucell_cells`.

**E4 - The Januszyk run is capped at 60,000 cells** (`--max-cells 60000`) out of
354,533 development-split CD8 cells, subsampled proportionally within each
pseudo-sample with a floor of 20 cells per group. All Januszyk numbers are
provisional at that scope.

**E5 - `grnboost_local.py` is used unmodified**, including its own caveat that
it has never been checked against `arboreto.algo.grnboost2` output (that entry
point cannot run in this sandbox at all).

---

## 4. What is deliberately left for agents

- **C6, the TF -> receptor layer.** Implemented at its minimum: an edge exists
  if the receptor is in the TF's regulon, and its sign is the sign of the
  Spearman correlation between regulon activity and receptor pseudobulk
  expression across pseudo-samples. There is **no** CollecTRI precision
  control, no state-conditional edge calling, no repressor model, no distinction
  between direct and indirect regulation, and no multiple-testing correction on
  the correlation p-values.
- **D2**: swapping AUCell for personalised PageRank over the regulon network.
- **C7** is produced as a ranked shortlist but is not optimised.
- Nothing in this pipeline corrects P-values for multiplicity, because Chung
  did not. An agent that adds FDR control and still recovers the ground truth
  is strictly better than this baseline.

---

## 5. Results of the frozen run

### 5.1 Primary substrate — GSE156728 development split (Zheng 2021)

74,145 cells after dropping ISG and MAIT and requiring >= 20 cells per
donor x state pseudo-sample; 169 of 174 pseudo-samples retained across 29
donors, 6 states and 6 tumour types. 10,636 genes passed the 1%-of-cells
filter; 81 Chung reference TFs were rescued by the explicit union and 0
receptors needed rescuing, giving 10,717 genes. **11 of the 309 Chung TFs are
absent from the expression matrix entirely** and could never be recovered:
BMAL1, CPHXL;CPHXL2, FOXF2, GC, MEIS3;MEIS3P2, MEOX2, MSGN1, POU5F1;POU5F1B, RFX4, SPIC, ZNF324;ZNF324B.

GRNBoost2 ran on a 25,178-cell state-stratified subsample (2.3 h on 11
cores); AUCell scored all 74,145 cells. 3,318 modules -> 2,634 enriched
(TF, motif) rows -> **182 regulons** (median 32 targets).
End-to-end cost 2.9 h (sum of stage timers).

| criterion | value |
|---|---|
| **C1** recall of the 34 TEXterm single-taskers | **3/34 = 0.088**, bootstrap CI [0.000, 0.206] |
| C1 recovered | BATF, EOMES, IRF8 |
| C1 ceiling given regulon coverage | 0.265 (11 of 34 have a regulon; 2 of those are flagged universal) |
| **C2** label-permutation null (100 permutations) | null recall 0.0024 +/- 0.0080, max 0.029, empirical P = 0.0099 |
| C2 verdict | literal pre-registered rule: C1 SCORES ZERO; permutation test: PASS |
| **C3** AUROC, 34 TEXterm vs 20 TRM | **0.559** (fixed denominators); 0.609 over the 11+10 TFs actually scored |
| **C4** leave-one-tumour-type-out | 46/47 = 0.979 replicate in >= 4 of 6 folds |
| **C5** donor bootstrap (100 reps, 29 donors) | 42/47 = 0.894 survive at >= 80% |
| **C6** TF -> receptor edges | 40 edges, 33 at P<0.05, over 25 TFs — minimal by design |
| **C7** shortlist | 25 ranked TFs; 19 not in the Chung reference |

Round 1 called {'TEM': 10, 'TEX': 29, 'TK': 14, 'TM': 39, 'TRM': 2, 'naive': 15} TFs per state; round 2 split them into
{'multi': 106, 'TEX_single': 47, 'TRM_single': 11}. 18 TFs were flagged universal.

**TF-TF network.** W was 182 TFs x 10711 regulatees,
9.3% non-zero. Chung's literal `sd <= 1` cut would have kept
**1** regulatee (see D6); the rank-equivalent filter kept
5355. Graphical lasso at alpha = 0.03 gave
2446 edges (14.9% of TF pairs, target 15%). The
shuffled-edge-weight null gave **459 edges at the same alpha**
(19% of the real count) — Chung reported zero. The null
first reaches zero at alpha = 0.08, so the 15% density target and a
clean null are not simultaneously achievable here; both numbers are reported
rather than picking the flattering one. Leiden (resolution 0.9, modularity
objective) found **8 communities** (modularity 0.129),
sizes {'0': 38, '1': 28, '2': 26, '3': 25, '4': 21, '5': 20, '6': 18, '7': 6}, with 879 enriched terms at
Benjamini-Hochberg q < 0.05.

### 5.2 Secondary substrate — Januszyk 2026 human CD8 intermediate

**C1, C2, C3, C4 and C5 are NOT ASSESSABLE on this file's published labels,
and the pipeline reports that rather than forcing the contrast.** `cellType_fine`
carries exactly three CD8 categories — `Lym T CD8+/GZMB+`, `Lym T CD8+/GZMK+`,
`Lym T CD8+/ISG15+`. There is no TRM label and no TEX label, so the
TEXterm-vs-TRM second-round test that C1 and C3 are defined on does not exist.

The pipeline itself runs cleanly on the substrate: 354,533 development-split
cells -> 71,291 after the 60,000-cell cap (E4) -> 1,693 donor x state
pseudo-samples across 33 cancers -> 219 regulons -> a
219 x 1693 activity matrix, a 3062-edge TF-TF network
(8 communities) and 44 TF -> receptor edges. Total
runtime 3.0 h.

**Surrogate contrast, reported only as a negative control.** Substituting
GZMB+ vs GZMK+ for TEX vs TRM yields 0/34 recovery and an AUROC of
0.329 — **below chance**, with zero GZMB-selective calls
({'multi': 152, 'CD8_GZMK_single': 49}). The GZMB/GZMK axis is not the TEX/TRM axis, and
treating it as one gives a worse-than-random answer. This is evidence against
forcing the mapping, not a Stage 3 score. It is stored in
`stage3_reference_results.json` under `runs.januszyk_surrogate` and must not be
quoted as C1 or C3.

### 5.3 Honest reading of the primary numbers

1. The binding constraint is **regulon coverage, not statistics**: only
   11 of Chung's 34 TEXterm single-taskers have a regulon at all, so C1
   cannot exceed 0.265 however good the downstream test is. Chung's own
   human result was 19/34 by TF activity and 24/34 by expression.
2. More cells produced **fewer** regulons, not more: the 6,958-cell shake-out
   run gave 225 regulons and covered 13 of the 34, while the 25,178-cell run
   gave 182 and covers 11. `modules_from_adjacencies` returned 3,318
   modules at 25,178 cells versus 4,965 at 6,958. Regulon yield here is not
   monotone in cell count, and anyone tuning this should measure rather than
   assume.
3. C2's two verdicts disagree and both are reported. The real recall beats the
   permutation null (P = 0.0099; null never exceeded 0.029),
   but the literal pre-registered rule zeroes C1 because a near-zero null falls
   inside a bootstrap CI whose lower bound is 0. The rule needs rewording
   before freeze; it cannot be satisfied by any low-recall method.
4. C4 (0.98) and C5 (0.89) are high because they measure
   the stability of whatever the method calls, not its correctness. A method
   can be stably wrong. They should never be read without C1 and C3.
5. 6 of Chung's 20 TRM single-taskers (ATF3, FOSB, FOSL2, JUNB, KLF6, REL) and
   2 of the 34 TEXterm single-taskers (JUND, NFE2L1) are absorbed by the
   universal-TF rule. That rule is Chung's, applied verbatim (D8), but AUCell's
   compressed dynamic range makes it bite harder than it would on PageRank.
