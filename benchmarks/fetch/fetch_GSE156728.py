#!/usr/bin/env python
"""Fetch + build GSE156728 CD8 T cells (Zheng et al. 2021 Science, pan-cancer tumour-infiltrating T cells).

Paper: "Pan-cancer single-cell landscape of tumor-infiltrating T cells", Science 2021,
doi:10.1126/science.abe6474, PMID 34914499.

The GEO supplementary GSE156728_metadata.txt.gz carries the authors' CD8 meta-cluster labels
(`meta.cluster`, 17 CD8 meta-clusters CD8.c01 ... CD8.c17) for every cell. GEO holds 10x CD8 counts for
8 cancer types as series supplementary files and for OV and FTC inside GSE156728_RAW.tar
(GSM4743199_OV_10X, GSM4743231_FTC_10X), plus 300 Smart-seq2 CD8 cells (CHOL, GSM4743237_CHOL_SS2).
Genes: the 10x files carry two gene sets (24,148 or 28,855 symbols); only genes present in every 10x file
are kept, so no cell gets structural zeros for an unmeasured gene. CHOL Smart-seq2 (read counts, not UMIs)
is written to its own validation file and never merged with the 10x cells.

FROZEN CANCER-TYPE SPLIT (no cancer type in both roles; donors are nested in cancer types):
  development: BC, OV, RC, UCEC, THCA, FTC  -> GSE156728_CD8T_development.h5ad
  validation : BCL, ESCA, MM, PACA          -> GSE156728_CD8T_validation.h5ad
  validation : CHOL (Smart-seq2, 300 cells) -> GSE156728_CD8T_validation_CHOL_SmartSeq2.h5ad
Rationale: every cancer type that also occurs in another development source (ProjecTILs human CD8
reference: breast, endometrial, renal, lung, HNSCC, melanoma, skin SCC/BCC) is on the development side,
organ systems are not split (thyroid THCA+FTC together; gynaecological OV+UCEC together), and the
validation side keeps two haematological cancers absent from the Januszyk 2026 atlas (BCL, MM) plus two
GI carcinomas (ESCA, PACA) and every one of the 17 meta-clusters.

Usage: python fetch_GSE156728.py --raw raw --out benchmarks
"""
import gzip
import tarfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # bench_common.py sits next to this script
import bench_common as bc  # noqa: E402

ACC = "GSE156728"
DOI = "10.1126/science.abe6474"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156728/suppl"
COUNTS = {  # file: md5 as served by GEO (2020-08-22 upload)
    "GSE156728_BC_10X.CD8.counts.txt.gz": "e435ee1d5c7ac70a656c761b858177d8",
    "GSE156728_BCL_10X.CD8.counts.txt.gz": "407ac15c6cfbecd43c8b38a579288169",
    "GSE156728_ESCA_10X.CD8.counts.txt.gz": "442f3b0ba241968b0863b6da06619b5f",
    "GSE156728_MM_10X.CD8.counts.txt.gz": "0970fbef80779bca2fe207cc289f147a",
    "GSE156728_PACA_10X.CD8.counts.txt.gz": "3725cafd4fe2d650885106f521fc0ab2",
    "GSE156728_RC_10X.CD8.counts.txt.gz": "bae884494630cd3154eaec145e9f0da2",
    "GSE156728_THCA_10X.CD8.counts.txt.gz": "17cbed62441e458237edbbcbd045efe8",
    "GSE156728_UCEC_10X.CD8.counts.txt.gz": "c960cfc7aa4e483811c409f1d4ba94f7",
}
RAW_TAR = ("GSE156728_RAW.tar", "93909d0a38be7dc354e44307ecb80796")  # GEO 2024-02-01 build, 16,261,120 B
TAR_10X = ["GSM4743199_OV_10X.CD8.counts.txt.gz", "GSM4743231_FTC_10X.CD8.counts.txt.gz"]
TAR_SS2 = "GSM4743237_CHOL_SS2.CD8.counts.txt.gz"
META = ("GSE156728_metadata.txt.gz", "b0d28608511f3d2324b9a8ef999782ba")
VDJ = ("GSE156728_10X_VDJ.merge.txt.gz", "6380f55c26844927d7466d363ef172e6")
SPLIT = {"BC": "development", "OV": "development", "RC": "development", "UCEC": "development",
         "THCA": "development", "FTC": "development",
         "BCL": "validation", "ESCA": "validation", "MM": "validation", "PACA": "validation",
         "CHOL": "validation"}
LOC = {"T": "tumour", "N": "adjacent_normal", "P": "blood"}


def read_dense_counts(path, chunk=2000):
    """genes x cells tab-separated integer text -> (CSR cells x genes, cells, genes)."""
    with gzip.open(path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
    cells = header[1:]
    genes, blocks = [], []
    for df in pd.read_csv(path, sep="\t", index_col=0, chunksize=chunk, dtype={c: np.float32 for c in cells}):
        genes.extend(df.index.astype(str))
        blocks.append(sp.csr_matrix(df.values.astype(np.float32)))
    m = sp.vstack(blocks).T.tocsr()
    return m, cells, genes


def tcr_table(vdj_path):
    v = pd.read_csv(vdj_path, sep="\t")
    v = v[(v["is_cell"] == True) & (v["high_confidence"] == True) & (v["productive"] == True)  # noqa: E712
          & v["chain"].isin(["TRA", "TRB"])]
    v = v.sort_values("umis", ascending=False).drop_duplicates(["library.id", "barcode", "chain"])
    w = v.pivot_table(index=["library.id", "barcode"], columns="chain",
                      values=["v_gene", "cdr3", "cdr3_nt"], aggfunc="first")
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    return w.reset_index()


def main():
    args = bc.cli(__doc__)
    raw = Path(args.raw) / ACC
    out = Path(args.out) / ACC
    paths = {f: bc.download(f"{BASE}/{f}", raw / f, m) for f, m in COUNTS.items()}
    meta_p = bc.download(f"{BASE}/{META[0]}", raw / META[0], META[1])
    vdj_p = bc.download(f"{BASE}/{VDJ[0]}", raw / VDJ[0], VDJ[1])
    tar_p = bc.download(f"{BASE}/{RAW_TAR[0]}", raw / RAW_TAR[0], RAW_TAR[1])
    with tarfile.open(tar_p) as tf:
        for m in TAR_10X + [TAR_SS2]:
            if not (raw / m).exists():
                tf.extract(m, raw)
    for m in TAR_10X:
        paths[m] = raw / m

    meta = pd.read_csv(meta_p, sep="\t")
    cd8 = meta[meta["meta.cluster"].str.startswith("CD8") & (meta["platform"] == "10X")].set_index("cellID")
    assert cd8.index.is_unique

    mats, per_file = [], {}
    for f, p in paths.items():
        m, cells, genes = read_dense_counts(p)
        per_file[f] = {"cells": len(cells), "genes": len(genes),
                       "cells_in_metadata": int(pd.Index(cells).isin(cd8.index).sum()),
                       "integer": bool(np.all(m.data == np.round(m.data)))}
        mats.append((m, cells, genes))
        print(f"[read] {f}: {m.shape}")
    common = set(mats[0][2])
    for _, _, g in mats[1:]:
        common &= set(g)
    common = [g for g in mats[0][2] if g in common]
    union = set().union(*[set(g) for _, _, g in mats])
    Xs, cells_all = [], []
    for m, cells, genes in mats:
        gi = pd.Index(genes).get_indexer(common)
        Xs.append(m[:, gi])
        cells_all.extend(cells)
    X = sp.vstack(Xs).tocsr()
    cells_all = pd.Index(cells_all)
    assert cells_all.is_unique
    missing = cd8.index.difference(cells_all)
    extra = cells_all.difference(cd8.index)
    assert len(extra) == 0, f"{len(extra)} matrix cells lack metadata"
    assert len(missing) == 0, f"{len(missing)} metadata CD8 10x cells have no counts"

    md = cd8.loc[cells_all].copy()
    t = tcr_table(vdj_p)
    t["key"] = t["library.id"] + "|" + t["barcode"]
    t = t.set_index("key")
    k = md["libraryID"] + "|" + md.index
    md.insert(0, "dataset", ACC)
    md.insert(1, "donor_id", md["patient"].astype(str))
    md.insert(2, "sample_id", md["libraryID"].astype(str))
    md.insert(3, "tissue", md["loc"].map(LOC).astype(object))
    md.insert(4, "cancer_type", md["cancerType"].astype(str))
    md.insert(5, "author_label", md["meta.cluster"].astype(str))
    for c in ["v_gene_TRA", "cdr3_TRA", "cdr3_nt_TRA", "v_gene_TRB", "cdr3_TRB", "cdr3_nt_TRB"]:
        md["tcr_" + c] = t[c].reindex(k).values if c in t else np.nan
    clon = (md["tcr_v_gene_TRA"].astype(str) + ":" + md["tcr_cdr3_nt_TRA"].astype(str) + "|" +
            md["tcr_v_gene_TRB"].astype(str) + ":" + md["tcr_cdr3_nt_TRB"].astype(str))
    has = md["tcr_cdr3_nt_TRB"].notna() | md["tcr_cdr3_nt_TRA"].notna()
    md["tcr_clonotype"] = np.where(has, clon, None)
    md["tcr_clone_size"] = np.nan
    md.loc[has, "tcr_clone_size"] = md[has].groupby(["donor_id", "tcr_clonotype"])["dataset"].transform("size").values
    md["benchmark_role"] = md["cancerType"].map(SPLIT)
    assert md["benchmark_role"].notna().all(), set(md.loc[md.benchmark_role.isna(), "cancerType"])

    var, n_dup = bc.unique_var_names(common)
    base_rep = {"dataset": ACC, "paper_doi": DOI, "pmid": "34914499",
                "sources": dict({f: {"url": f"{BASE}/{f}", "md5": m} for f, m in
                                 list(COUNTS.items()) + [META, VDJ, RAW_TAR]},
                                **{m: {"url": f"{BASE}/{RAW_TAR[0]}", "member_of": RAW_TAR[0]}
                                   for m in TAR_10X + [TAR_SS2]}),
                "label_column": "meta.cluster", "per_file": per_file,
                "genes_common_to_all_files": len(common), "genes_union": len(union),
                "duplicate_gene_symbols_renamed": n_dup,
                "metadata_cd8_10x_cells": int(len(cd8)), "metadata_cd8_cells_without_counts": int(len(missing)),
                "smartseq2_cd8_cells_in_metadata": int(((meta["meta.cluster"].str.startswith("CD8")) &
                                                        (meta["platform"] != "10X")).sum()),
                "split": SPLIT}
    for role in ["development", "validation"]:
        sel = (md["benchmark_role"] == role).values
        a = ad.AnnData(X=X[sel], obs=bc.clean_obs(md[sel]), var=pd.DataFrame(index=var))
        rep = dict(base_rep, subset=f"CD8T_{role}", role=role,
                   cancer_types=sorted(md.loc[sel, "cancerType"].unique()),
                   n_cells_with_TCR=int(has[sel].sum()))
        bc.write_outputs(a, out, f"{ACC}_CD8T_{role}", rep, ["meta.cluster"])

    # CHOL Smart-seq2 (separate platform; read counts) -> its own validation file
    m, cells, genes = read_dense_counts(raw / TAR_SS2)
    ss2 = meta[meta["meta.cluster"].str.startswith("CD8") & (meta["platform"] == "SmartSeq2")].set_index("cellID")
    assert set(cells) == set(ss2.index), "CHOL SS2 cells differ from metadata"
    md2 = ss2.loc[cells].copy()
    md2.insert(0, "dataset", ACC)
    md2.insert(1, "donor_id", md2["patient"].astype(str))
    md2.insert(2, "sample_id", md2["libraryID"].astype(str))
    md2.insert(3, "tissue", md2["loc"].map(LOC).astype(object))
    md2.insert(4, "cancer_type", md2["cancerType"].astype(str))
    md2.insert(5, "author_label", md2["meta.cluster"].astype(str))
    md2["benchmark_role"] = "validation"
    var2, nd2 = bc.unique_var_names(genes)
    a2 = ad.AnnData(X=m, obs=bc.clean_obs(md2), var=pd.DataFrame(index=var2))
    rep2 = dict(base_rep, subset="CD8T_validation_CHOL_SmartSeq2", role="validation", cancer_types=["CHOL"],
                platform="Smart-seq2 (read counts, not UMIs; do not pool with 10x)",
                duplicate_gene_symbols_renamed=nd2, per_file={TAR_SS2: {"cells": len(cells), "genes": len(genes)}})
    bc.write_outputs(a2, out, f"{ACC}_CD8T_validation_CHOL_SmartSeq2", rep2, ["meta.cluster"])


if __name__ == "__main__":
    main()
