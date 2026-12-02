# Benchmark data staging report (track: Benchmark data)

Date: 2026-11-26. Scope: independent labelled human CD8 T cell datasets and ProjecTILs reference maps for the Stage 2
pre-registered scorer, with a frozen development/validation split. All data are public (GEO, figshare CC BY 4.0).
Every file was downloaded from these public sources and rebuilt by the scripts in `benchmarks/fetch/`.

## What was staged

Data folder: `$TCELL_DATA/benchmarks/<folder>/<h5ad>` (1.56 GB total).
Each h5ad has `X` = raw counts (float32 CSR), standard obs columns `dataset, donor_id, sample_id, tissue, cancer_type,
author_label` plus every author column verbatim, TCR columns where the deposit has them (`tcr_clonotype`,
`tcr_clone_size`, CDR3/V genes), and `uns['benchmark_provenance']` (JSON: sources, md5s, label counts, checks).
`md5` is of the h5ad file as staged; `content_md5` is a deterministic checksum of the matrix, cell ids, gene ids and
primary label (the file md5 changes on every rebuild because the provenance carries a build timestamp; compare
rebuilds on `content_md5`).

| folder | h5ad | role | n_cells | n_genes | n_donors | n_samples | label_column | bytes | md5 | content_md5 |
|---|---|---|---|---|---|---|---|---|---|---|
| GSE156728 | GSE156728_CD8T_development.h5ad | development | 78495 | 24148 | 29 | 54 | meta.cluster | 310007377 | 7df1e098c8e6f659318caeea02ae86e9 | 9e05dfd39a9267aa65c0bbd61864ec21 |
| GSE156728 | GSE156728_CD8T_validation.h5ad | validation | 30594 | 24148 | 18 | 29 | meta.cluster | 121931533 | 862bf258fff5530511bb3fb1e3149563 | a9c6e11d6cbb145c0d1fd90bd3635721 |
| GSE156728 | GSE156728_CD8T_validation_CHOL_SmartSeq2.h5ad | validation | 300 | 12582 | 1 | 300 | meta.cluster | 3872404 | 17625b1747c06dc46537e69620ca2f2b | 69248cf85df86e18642f4f7c23d212d5 |
| GSE179994 | GSE179994_CD8T.h5ad | development | 59656 | 19790 | 36 | 47 | cluster | 185262325 | c6a053214ba475bcea427b8d8ca93d15 | b81c42c975d44947ef2736245838d3db |
| GSE266919 | GSE266919_CD8T.h5ad | validation | 127782 | 19701 | 43 | 76 | Subset | 360006995 | 8ae0d5a808957e50b34833ef5aa44fd9 | fcf2ea44748fbd673b09efea71eb3f3d |
| GSE286827 | GSE286827_CD8T_all.h5ad | validation | 43192 | 33694 | 29 | 57 | cd8t_subcluster | 172333187 | 58e39598df9394622f6f83691310ab81 | b61bd4c3597c80d98df01da8e5e0394c |
| GSE286827 | GSE286827_TumorSpecific_CD8T.h5ad | validation | 16599 | 33694 | 16 | 30 | tpex_subcluster | 69086097 | 8b679716c55e04ec86b2db1ee97d5339 | 5cd3680f7f9c87b6e5f82981c69809ae |
| projectils | CD8T_human_ref_v1.h5ad | reference | 10045 | 27407 | 15 | 20 | functional.cluster | 102655500 | 1465c22f541b0e4e7b665c7db9738e9a | 5d4d87b815be8e9476784f98137e24f7 |
| projectils | ref_TILAtlas_mouse_v1.h5ad | reference | 16803 | 27231 | 18 | 18 | functional.cluster | 215250429 | a0f4da9024b275d50985b2f6f288c85d | 9fb6766b1529a2f8990b9d36adcffcc8 |
| projectils | sketched_CD8T_human_ref_v1.h5ad | reference | 1400 | 27407 | 15 | 20 | functional.cluster | 15627483 | 0f42218ada5741cb3ca40cc80f741dbd | 4605fe3850aba96fba4cd44870712e33 |

## Provenance: source files (all md5-verified)

| file | bytes | md5 | md5_check |
|---|---|---|---|
| CD8T_human_ref_v1.rds | 257797783 | 524d9a554241f18ad3bb976c88c6a179 | matches figshare computed_md5 |
| GSE156728_10X_VDJ.merge.txt.gz | 11156632 | 6380f55c26844927d7466d363ef172e6 | pinned in fetch script |
| GSE156728_BCL_10X.CD8.counts.txt.gz | 7151121 | 407ac15c6cfbecd43c8b38a579288169 | pinned in fetch script |
| GSE156728_BC_10X.CD8.counts.txt.gz | 8168108 | e435ee1d5c7ac70a656c761b858177d8 | pinned in fetch script |
| GSE156728_ESCA_10X.CD8.counts.txt.gz | 22166368 | 442f3b0ba241968b0863b6da06619b5f | pinned in fetch script |
| GSE156728_MM_10X.CD8.counts.txt.gz | 16616485 | 0970fbef80779bca2fe207cc289f147a | pinned in fetch script |
| GSE156728_PACA_10X.CD8.counts.txt.gz | 10907223 | 3725cafd4fe2d650885106f521fc0ab2 | pinned in fetch script |
| GSE156728_RAW.tar | 16261120 | 93909d0a38be7dc354e44307ecb80796 | pinned in fetch script |
| GSE156728_RC_10X.CD8.counts.txt.gz | 28077900 | bae884494630cd3154eaec145e9f0da2 | pinned in fetch script |
| GSE156728_THCA_10X.CD8.counts.txt.gz | 58276189 | 17cbed62441e458237edbbcbd045efe8 | pinned in fetch script |
| GSE156728_UCEC_10X.CD8.counts.txt.gz | 35907287 | c960cfc7aa4e483811c409f1d4ba94f7 | pinned in fetch script |
| GSE156728_metadata.txt.gz | 1329721 | b0d28608511f3d2324b9a8ef999782ba | pinned in fetch script |
| GSE179994_Tcell.metadata.tsv.gz | 935774 | 032a75d36b46c314251d55b401ec8a22 | pinned in fetch script |
| GSE179994_all.Tcell.rawCounts.rds.gz | 441470188 | a0abd966fec8109c03605c1873e3627f | pinned in fetch script |
| GSE179994_all.scTCR.tsv.gz | 6775654 | d497f04dfd71d57e414f14c7f35f29a6 | pinned in fetch script |
| GSE266919_CD8Tcell.rds.gz | 363265144 | c27dd124a61027d12529dd5665309f4e | pinned in fetch script |
| GSE286827_countdata_CD8T.rds.gz | 152844441 | f8fc388325aa3cf91860d9bb0a32b15f | pinned in fetch script |
| GSE286827_countdata_TumorSpecific_CD8T.rds.gz | 60203661 | acd7329664e7392928ba829704b1e93d | pinned in fetch script |
| GSE286827_metadata_CD8T_TCR.rds.gz | 1147150 | a2ada253f7ce88ec2b9f4eaf976f84e5 | pinned in fetch script |
| GSE286827_metadata_TumorSpecific_CD8T.rds.gz | 537047 | c299eca57c6735093d150ab8683892ce | pinned in fetch script |
| ref_TILAtlas_mouse_v1.rds | 495696162 | 679c7fe3cb1737e43cc2f84350331253 | matches figshare computed_md5 |
| sketched_CD8T_human_ref_v1.rds | 41494590 | be86058ddafdd0154faf0485286b86e7 | matches figshare computed_md5 |

URLs are in `source_files_md5.csv`. ProjecTILs map versions: CD8T_human_ref_v1 = figshare 23608308 v1 (file 41414556);
sketched_CD8T_human_ref_v1 = figshare 26310994 v1 (file 47714158), the map `get.reference.maps()` serves for human CD8
in ProjecTILs 3.7.0 (`inst/extdata/reference_links.csv`, carmonalab/ProjecTILs master 1159e17, 2025-12-19);
ref_TILAtlas_mouse_v1 = figshare 12478571 v3 (file 41398167), the default `load.reference.map()` map. Seurat object
versions 4.1.3 (human) and 4.9.9.9086 (mouse). The `.rds` originals are returned as artifacts (the laptop folder
refuses `.rds`).

## Papers

| accession | paper | DOI | PMID |
|---|---|---|---|
| GSE286827 | Cha et al. 2025 Cell Rep Med, 4-1BB+ Tregs and inhibitory progenitor exhausted T cells confer resistance to anti-PD-L1 and anti-CTLA-4 combination therapy (HNSCC, NCT03737968) | 10.1016/j.xcrm.2025.102408 | 41045934 |
| GSE266919 | Zhang et al. 2025 Cancer Cell, Distinct cellular mechanisms underlie chemotherapies and PD-L1 blockade combinations in triple-negative breast cancer | 10.1016/j.ccell.2025.01.007 | 39919737 |
| GSE179994 | Liu et al. 2022 Nat Cancer, Temporal single-cell tracing reveals clonal revival and expansion of precursor exhausted T cells during anti-PD-1 therapy in lung cancer | 10.1038/s43018-021-00292-8 | 35121991 |
| GSE156728 | Zheng et al. 2021 Science, Pan-cancer single-cell landscape of tumor-infiltrating T cells | 10.1126/science.abe6474 | 34914499 |
| ProjecTILs | Andreatta et al. 2021 Nat Commun | 10.1038/s41467-021-23324-4 | |

## How the h5ads are built (pure Python + scanpy stack; no R)

* `bench_common.py` reads `.rds` with `rdata` 1.1.0 from a decompressed stream on disk, patched for two gaps: R long
  vectors (length > 2^31-1; `rdata` reads the length as a 32-bit int and fails) and very large dense arrays, which are
  skipped by seek and streamed afterwards. GSE266919's SingleCellExperiment stores counts as a dense
  19,701 x 127,782 double matrix (2,517,433,182 values, 20.2 GB decompressed); it is streamed column by column into a
  sparse matrix (151,213,533 non-zeros, all integer), so the dense matrix is never held in memory; ~21 GB of scratch disk is needed. Peak memory of the script run was not
  measurable in the sandbox; an interactive parse of the same object peaked at 16.9 GB RSS, so plan for a 32 GB laptop. Per-cell UMI totals equal the authors' `n_counts` for all 127,782 cells;
  the authors' `n_genes` exceeds detected genes in 15,137 cells by 1-53 (genes removed after their QC).
* Zheng counts are tab-separated dense text read in 2,000-gene chunks; only the 24,148 genes present in every 10x file
  are kept (union is 28,855; BCL and MM files carry the extra 4,707). OV and FTC CD8 counts are inside `GSE156728_RAW.tar`.
* Runtimes on this laptop: GSE286827 19 s, GSE179994 15 s, ProjecTILs 26 s, GSE266919 55-65 s, GSE156728 ~4 min.
* Reproducibility: a second, independent run of fetch_GSE266919.py gave the same `content_md5`
  (fcf2ea44748fbd673b09efea71eb3f3d) with a different file md5 (build timestamp).
* Every script verifies input md5s, asserts metadata/matrix barcode equality, writes a build report and a per-label
  marker-detection table. Usage: `python fetch_<X>.py --raw <cache> --out <benchmarks dir> [--work <scratch>]`.

## Cross-check against an independent earlier build

An independent earlier build of the same GEO data (made with an R exporter; not public) was compared with this
public rebuild; they match exactly:

| dataset | ours_cells | earlier_cells | ours_genes | earlier_genes | cells_identical_set | genes_identical_set | X_nnz_ours_shared | X_identical_on_shared | X_n_differing_entries | label_counts_identical |
|---|---|---|---|---|---|---|---|---|---|---|
| GSE286827_TumorSpecific | 16599 | 16599 | 33694 | 33694 | True | True | 27981278 | True | 0 | True |
| GSE179994 | 59656 | 59656 | 19790 | 19790 | True | True | 78138021 | True | 0 | True |
| GSE266919 | 127782 | 127782 | 19701 | 19701 | True | True | 151213533 | True | 0 | True |
| GSE156728 (dev+val 10x) | 109089 | 109089 | 24148 | 24148 | True | True | 180896546 | True | 0 | True |

`X_identical_on_shared` means every entry of the count matrix is equal after aligning cells and genes. GEO raw files that
the earlier build also recorded match byte-for-byte (sha256): GSE266919_CD8Tcell.rds.gz, GSE179994_all.scTCR.tsv.gz,
GSE156728_metadata.txt.gz, GSE179994_series_matrix.txt.gz, GSE156728_RAW.tar. Not in the earlier build, so not cross-checked:
GSE286827_CD8T_all, Zheng CHOL Smart-seq2, the ProjecTILs maps.

## Independence checks

* Januszyk 2026 (190 human studies): none of GSE286827, GSE266919, GSE179994, GSE156728, GSE169246 (the TNBC cohort
  cited by GSE266919's paper), nor their DOIs, is in the study list. The nearest HNSCC study there is GSE181919
  (Choi et al. 2023); GSE286827 is the NCT03737968 trial cohort, so donor overlap is not expected but cannot be
  verified from public metadata.
* ProjecTILs human CD8 reference composition (`obs.Cohort`): GSE179994 2,474 cells (donors P1, P10, P14, P15, P35),
  GSE176021 1,815, GSE180268 1,633, GSE123814 (= GSE123813 cSCC, donor su010) 1,286, GSE159251 1,069, GSE139555 898,
  EGAS00001004809 541, PRJNA705464 329. No validation dataset is among them. GSE123813 is also a Januszyk study.
* Zheng split: 0 donors and 0 cancer types shared between development (29 donors) and validation (18 + 1 donors);
  all 17 meta-clusters on both sides.

## Role assignment (frozen) - see `benchmark_manifest.csv`

* development: Januszyk atlas (data track), Zheng development split (BC, OV, RC, UCEC, THCA, FTC), GSE179994.
* reference: ProjecTILs human CD8 (full and sketched), ProjecTILs mouse TIL.
* validation: Zheng validation split (BCL, ESCA, MM, PACA), Zheng CHOL Smart-seq2, GSE286827 tumour-specific and all-CD8,
  GSE266919. Memory-dilution pools A/B/C frozen in `memory_dilution_pools.csv` (seed 20261207); superseded on 2 Dec 2026 by
  benchmark v2 (`memory_dilution_pools_v2.csv`, see CALIBRATION.md).

## Departures from the plan

* GSE179994 is development, not held-out: 5 of its donors are inside the ProjecTILs human CD8 reference. If it must stay
  held out, either drop the ProjecTILs human CD8 maps from development, or score GSE179994 only on its 31 other donors
  as a held-out-donor (not held-out-study) test.
* GSE266919 `CD8_Tcm-CXCR4` is not used as a memory negative (marker evidence in `label_definitions.md`); it is pool C.
* Added beyond the task list: GSE286827 all-CD8 file (batch-matched memory negatives, pool B), Zheng CHOL Smart-seq2
  (300 cells, platform shift), the sketched ProjecTILs human CD8 map (the one `get.reference.maps()` serves).
* Zheng counts: genes restricted to the 24,148 measured in every 10x file (4,707 BCL/MM-only genes dropped).
* Counts in the mouse TIL atlas are not all UMIs: 410 Singer-study cells are TPM-like (flagged per cell).

## Open issues

* The ProjecTILs uwot UMAP models cannot be converted; Python-side projection must use the stored PCA rotation
  (`uns['pca_rotation']`, `uns['pca_center']`, `uns['pca_scale']`) or ProjecTILs in R.
* GSE266919's GEO series lists a second PMID (41629331, Xing et al. 2026 Nat Commun, paclitaxel and TREM2+
  macrophages) that re-uses the series; it is recorded as `geo_series_second_pmid` and is not the source of the CD8 labels.
* GSE179994 response labels (responsive / non-responsive) are not in the GEO metadata; only pre/post timepoint is staged.
* The ProjecTILs human CD4 map (built from Zheng 2021) is deliberately not staged; nothing should pull it in.
