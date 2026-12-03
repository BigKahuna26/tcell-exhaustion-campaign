+++
id = "s1-09"
stage = 1
kind = "analysis"
title = "Audit T-cell coverage across the tiers and reconstruct the published annotation workflow cell by cell"
[flags]
requires_validation = false
+++
Two jobs, in order. **First, audit coverage.** Enumerate every T cell in the staged tiers and record
what a selection on the three published CD8 labels leaves out, including cells no fine label can
reach. Write `coverage_audit.csv` as tier x label x split x n_cells with a named exclusion rule on
every row, and name every rule in the result. Count, separately, cells with no `cellType_fine`
value at all, cells whose expression is not staged, and T cells sitting inside the `NK KLRD1+` label.
The 11 published lymphoid labels contain no gamma-delta, MAIT, NKT, DN, DP or proliferating class,
so those cells are distributed across the labels that do exist: estimate them from markers, but the
authors applied **no ambient-RNA correction**, so a raw detection rate is not an estimate. Use the
B-cell labels as the known-negative control and report excess over that background (rule 6: a
transcript count is not a cell type). Verify at barcode level whether the intermediate tier is
exactly the CD8-labelled subset of the full lymphoid tier, and whether the small tier is a uniform
subsample, before using either for anything.

**Second, reconstruct the annotation.** Follow the Methods in
`literature/digests/digest_januszyk2026.md`: per-study log-normalisation, 2,000 HVGs per study,
scale, PCA 30, Harmony with batch key `study`, cluster, then annotate each cluster from the top 100
markers per population in Supplementary Table 6 (Lymphoid sheet). The deposited embeddings are
FULL-ATLAS, not the lineage-specific embedding behind Fig. 2h, so the lymphoid integration must be
re-run (this is the same constraint s1-04 works under; s1-04 asks at what resolution the three CD8
states emerge, this task asks how well the whole 11-population annotation reproduces cell by cell).
**Cluster naming must not use the deposited labels** — marker evidence only, or the comparison is
circular. Declare the resolution rule BEFORE looking at agreement. Then compare to `cellType_fine`
cell by cell on DEVELOPMENT cells and report adjusted Rand index, NMI, exact-label accuracy and a
confusion matrix, broken down by lineage, study and cancer type. Report the pipeline's agreement
with ITSELF (re-run with a different sketch seed) in the same table as its agreement with the
deposited labels: an agreement number means nothing without the ceiling it is measured against.
State which steps can only be approximated and why. Propose numeric acceptance criteria for "the
annotation was reconstructed", justified from the observed agreement distribution and the
self-agreement ceiling, not from round numbers. Verdict REPRODUCTION.

Notes from the pre-hackathon dry run (all numbers on DEVELOPMENT cells, n = 1,161,177 lymphoid):
- Coverage, the headline: of 629,430 T-labelled development cells, the three CD8 labels keep
  354,533 (56.3%) and exclude 274,897 CD4-lineage cells (43.7%). Scope is CD8 only, so that number
  is reported, not pipelined. Separately, 6,505,793 atlas cells (50.6%) carry no `cellType_fine`
  value and have no staged expression, so their T content is NOT assessable here — say so rather
  than estimating it.
- The intermediate tier is barcode-identical to the CD8-labelled subset of the full lymphoid tier
  (487,368 cells). The small tier is NOT uniform: 63.0% CD8, and it over-samples ISG15+ 14-fold
  relative to GZMK+ (33.8% vs 2.4% of the development pool). Do not use it for composition.
- `januszyk_split_v1.csv` must be joined on **(study, cancer)**, not `study`. Four studies
  (GSE123813, GSE125449, GSE151530, GSE189903) are split by cancer; a study-only join inflates the
  atlas from 12,855,771 to 13,189,066 rows. AGENTS.md section 3 now names the same key. Both readings
  put all four in validation, so no development data is at risk.
- Expected agreement at resolution 0.5 (11 clusters, matching the published count): exact-label
  accuracy 0.5263, ARI 0.3552, NMI 0.4305, lineage accuracy 0.7302. Floors: majority class 0.2248,
  permuted labels ARI -0.00003.
- Self-agreement across sketch seeds is accuracy 0.8325 and ARI 0.7826, so the reconstruction
  reaches 45% of its own ceiling. The two seeds agree with the deposited labels to within 0.0001
  accuracy. A shortfall this stable is a property of the published annotation, not of your seed.
  The replicate produced 12 clusters, not 11, at the same resolution — the cluster count itself is
  not seed-stable.
- **GZMB+ and GZMK+ best-match the same cluster** in every configuration tried, and ISG15+ reaches
  best-match F1 0.269. Five of eleven populations are absorbed into a neighbour (B germinal and B
  naive into B mem, GZMB+ and ISG15+ into GZMK+, Tfh into Treg). Expect the CD8-state criterion to
  FAIL and report it as a result, not a bug (rule 4).
- A second recursive iteration on the T compartment (the authors ran five) improves Tfh best-match
  F1 from 0.224 to 0.537 and Treg from 0.715 to 0.779, and does not separate the CD8 pair. Its
  forced one-to-one naming drops exact accuracy to 0.2812 against iteration 1's 0.5431 on the same
  cells while naming-independent ARI moves +0.0015: that is a naming artifact, so report the ARI.
- If you cluster ALL cells instead of a sketch, a k=15 kNN graph fragments into 7,404 components
  with 111,168 cells in micro-clusters, 97.8% of them from GSE167036. k=30 reduces cells outside
  the giant component to 34,817; the sketch graph has one component. This is a known property of
  that study here, not a bug in your code.
- `seurat_v3` HVG selection raises a loess near-singularity on small studies. Run HVG per study with
  a skip-and-record fallback (2 of 112 studies at iteration 1, 9 of 112 at iteration 2) rather than
  one global call, and list the skipped studies in `analyst_supplied`.
- Approximations you cannot avoid, all of which belong in the result: only one of the authors' three
  integrations is deposited, so the union-of-three lineage pooling is unreproducible; leverage-score
  sketching has to be replaced with uniform sampling, which under-represents the rare ISG15+ state;
  cluster resolutions are not reported; the deposited object is already post-contaminant-removal, so
  the five recursive iterations cannot be re-run from it; and SingleR/scATOMIC/inferCNV broad typing
  needs epithelial cells that are not deposited.
