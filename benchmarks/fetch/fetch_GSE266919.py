#!/usr/bin/env python
"""Fetch + build GSE266919 CD8 T cells (Zhang et al. 2025 Cancer Cell, advanced TNBC,
(nab-)paclitaxel +/- atezolizumab). doi:10.1016/j.ccell.2025.01.007, PMID 39919737.

The GEO object is a SingleCellExperiment whose `counts` assay is a DENSE 19,701 x 127,782 double
matrix (2.5e9 values, ~20 GB once decompressed). This script streams it column by column into a
sparse matrix, so peak RAM stays at a few GB, but it needs ~21 GB of free disk in --work.

Output (in <out>/GSE266919/): GSE266919_CD8T.h5ad with author label `Subset`
(CD8_Tn-CCR7, CD8_Tcm-CXCR4, CD8_Tem-CCL4, CD8_Tsem-EOMES, CD8_Teff-GNLY, CD8_Tex-PDCD1,
CD8_Tex-GZMB, CD8_Tex-ISG15, CD8_Tex-MKI67, CD8_Tisg-ISG15, CD8_Tstr-HSPA1A, CD8_MAIT-KLRB1).
ROLE: validation - memory negative class for the Tpex-vs-memory (memory-dilution) test.

Usage: python fetch_GSE266919.py --raw raw --out benchmarks [--work /big/scratch]
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # bench_common.py sits next to this script
import bench_common as bc  # noqa: E402

ACC = "GSE266919"
DOI = "10.1016/j.ccell.2025.01.007"
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE266nnn/GSE266919/suppl/GSE266919_CD8Tcell.rds.gz"
MD5 = "c27dd124a61027d12529dd5665309f4e"  # as served by GEO (2024-10-31 upload), 363,265,144 bytes

# GEO: "78 tumor biopsy samples" from advanced TNBC; the deposit gives the biopsy site only
TISSUE = {"breast": "tumour_biopsy_breast", "chest_wall": "tumour_biopsy_chest_wall",
          "liver": "tumour_biopsy_liver", "lymph_node": "tumour_biopsy_lymph_node"}


def main():
    args = bc.cli(__doc__)
    raw = Path(args.raw) / ACC
    work = Path(args.work or raw)
    out = Path(args.out) / ACC
    p = bc.download(URL, raw / Path(URL).name, MD5)

    obj, skipped, xdr = bc.read_rds_tree(p, workdir=work, keep_xdr=True)
    A = bc.attrs(obj)
    assert bc.rclass(obj)[0] == "SingleCellExperiment"
    coldata = bc.dframe_to_pandas(A["colData"])
    genes = bc.rstr(bc.slot(bc.slot(A["rowRanges"], "partitioning"), "NAMES"))
    assays = bc.named_list(bc.slot(bc.slot(A["assays"], "data"), "listData"))
    assert list(assays) == ["counts"], list(assays)
    cnt = assays["counts"]
    nrow, ncol = [int(v) for v in bc.slot(cnt, "dim").value]
    rn, cn = [bc.rstr(bc.deref(z)) for z in bc.slot(cnt, "dimnames").value]
    assert rn == genes and cn == list(coldata.index)
    big = [s for s in skipped if s[1] == nrow * ncol]
    assert len(big) == 1, skipped
    X = bc.stream_dense_to_csr(xdr, big[0][2], nrow, ncol)
    if xdr != p:
        Path(xdr).unlink()
    del obj, A, assays, cnt

    # integrity checks against the authors' own per-cell QC columns
    umi_ok = bool(np.allclose(np.asarray(X.sum(1)).ravel(), coldata["n_counts"].values))
    ngenes_le = bool(np.all(np.diff(X.indptr) <= coldata["n_genes"].values))
    assert umi_ok, "per-cell UMI totals differ from colData n_counts"

    md = coldata.copy()
    md.insert(0, "dataset", ACC)
    md.insert(1, "donor_id", md["Patient"].astype(str))
    md.insert(2, "sample_id", md["Sample"].astype(str))
    md.insert(3, "tissue", md["Tissue"].map(TISSUE).astype(object))
    md.insert(4, "cancer_type", "TNBC")
    md.insert(5, "author_label", md["Subset"].astype(object))
    var, n_dup = bc.unique_var_names(genes)
    adata = ad.AnnData(X=X, obs=bc.clean_obs(md), var=pd.DataFrame(index=var))
    rep = {"dataset": ACC, "subset": "CD8T", "paper_doi": DOI, "pmid": "39919737",
           "geo_series_second_pmid": {"pmid": "41629331", "doi": "10.1038/s41467-026-69060-5",
                                      "what": ("second publication listed on the GEO series: Xing et al. 2026 Nat Commun, "
                                               "paclitaxel and TREM2+ macrophages; re-uses the series, not the source "
                                               "of the CD8 labels")},
           "sources": {Path(URL).name: {"url": URL, "md5": MD5}},
           "label_column": "Subset", "duplicate_gene_symbols_renamed": n_dup,
           "check_umi_totals_equal_colData_n_counts": umi_ok,
           "check_detected_genes_le_colData_n_genes": ngenes_le,
           "note": ("per the abstract the cohort integrates published and new scRNA-seq data; the same group's "
                    "earlier TNBC cohort cited by the paper is Zhang et al. 2021 Cancer Cell "
                    "(doi:10.1016/j.ccell.2021.09.010, GEO GSE169246). Neither that DOI/accession nor "
                    "GSE266919 is in the Januszyk 2026 190-study list."),
           "role": "validation (memory negative class; never for development)"}
    bc.write_outputs(adata, out, f"{ACC}_CD8T", rep, ["Subset"])


if __name__ == "__main__":
    main()
