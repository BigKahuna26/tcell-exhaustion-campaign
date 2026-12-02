#!/usr/bin/env python
"""Fetch + convert the ProjecTILs reference maps (Andreatta et al. 2021 Nat Commun,
doi:10.1038/s41467-021-23324-4) from figshare (CC BY 4.0) to .h5ad, verifying figshare md5s.

Maps (URLs and md5s from the figshare API, as used by ProjecTILs get.reference.maps(),
reference_links.csv at carmonalab/ProjecTILs master 1159e17, package version 3.7.0):
  CD8T_human_ref_v1.rds           figshare article 23608308 v1 file 41414556  human CD8 TIL map (10,045 cells)
  sketched_CD8T_human_ref_v1.rds  figshare article 26310994 v1 file 47714158  light version served by
                                  get.reference.maps(collection='human', reference='CD8') (1,400 cells)
  ref_TILAtlas_mouse_v1.rds       figshare article 12478571 v3 file 41398167  mouse TIL atlas (default map)

Each h5ad: X = RNA counts (raw integers), layers['logcounts'] = RNA 'data' slot, obsm X_pca / X_umap =
the authors' reference embeddings, obsm X_integrated = 'integrated' assay data (genes in
uns['integrated_genes']), uns pca_feature_loadings (+ pca_center/pca_scale when present), obs = full
metadata with `functional.cluster` = reference state label. The uwot/umap model objects cannot be
converted; use ProjecTILs in R for true projection, or the stored PCA rotation for a Python approximation.

ROLE: reference / development. The human CD8 map contains 2,474 cells from GSE179994 (donors P1, P10,
P14, P15, P35), so GSE179994 must stay on the development side.

Usage: python fetch_projectils.py --raw raw --out benchmarks
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # bench_common.py sits next to this script
import bench_common as bc  # noqa: E402

MAPS = {
    "CD8T_human_ref_v1": ("https://ndownloader.figshare.com/files/41414556", "524d9a554241f18ad3bb976c88c6a179",
                          "10.6084/m9.figshare.23608308.v1", "human"),
    "sketched_CD8T_human_ref_v1": ("https://ndownloader.figshare.com/files/47714158",
                                   "be86058ddafdd0154faf0485286b86e7", "10.6084/m9.figshare.26310994.v1", "human"),
    "ref_TILAtlas_mouse_v1": ("https://ndownloader.figshare.com/files/41398167", "679c7fe3cb1737e43cc2f84350331253",
                              "10.6084/m9.figshare.12478571.v3", "mouse"),
}


def prcomp_parts(obj):
    misc = bc.named_list(bc.slot(obj, "misc"))
    out = {}
    if "pca_object" in misc:
        po = bc.named_list(misc["pca_object"])
        for k in ("center", "scale"):
            if k in po and po[k].info.type.name == "REAL":
                out[f"pca_{k}"] = np.asarray(po[k].value, dtype=np.float64)
                nm = bc.attrs(po[k]).get("names")
                if nm is not None:
                    out[f"pca_{k}_genes"] = np.array(bc.rstr(nm), dtype=object)
        if "rotation" in po:
            arr, rn, cn = bc.dense_matrix(po["rotation"])
            out["pca_rotation"] = arr.astype(np.float32)
            out["pca_rotation_genes"] = np.array(rn, dtype=object)
    return out


def palette(obj):
    misc = bc.named_list(bc.slot(obj, "misc"))
    if "atlas.palette" not in misc:
        return None
    p = misc["atlas.palette"]
    try:
        return dict(zip(bc.rstr(bc.attrs(p)["names"]), bc.rstr(p)))
    except Exception:  # noqa: BLE001
        return None


def convert_one(name, path, url, md5, doi, species, out):
    obj, skipped = bc.read_rds_tree(path, workdir=Path(path).parent)
    assert not skipped, skipped
    summ = bc.seurat_summary(obj)
    md = bc.seurat_metadata(obj)
    md.columns = [str(c) for c in md.columns]
    X, cells, genes = bc.seurat_assay_matrix(obj, "RNA", "counts")
    L, cells2, genes2 = bc.seurat_assay_matrix(obj, "RNA", "data")
    assert cells == cells2 and genes == genes2 and list(md.index) == list(cells)
    I, icells, igenes = bc.seurat_assay_matrix(obj, "integrated", "data")
    assert icells == cells
    reds = bc.seurat_reductions(obj)
    pca_red = bc.named_list(bc.slot(obj, "reductions"))["pca"]
    load = bc.slot(pca_red, "feature.loadings")
    larr, lrn, _ = bc.dense_matrix(load)

    md = md.copy()
    md.insert(0, "dataset", f"ProjecTILs:{name}")
    if species == "human":
        md.insert(1, "donor_id", md["Sample"].astype(str))
        md.insert(2, "sample_id", md["SampleLabel"].astype(str))
        md.insert(3, "tissue", md["Type"].astype(str))
        md.insert(4, "cancer_type", md["Tissue"].astype(str))
    else:
        md.insert(1, "donor_id", md["Sample"].astype(str))
        md.insert(2, "sample_id", md["Sample"].astype(str))
        md.insert(3, "tissue", "mouse_tumour_or_dLN")
        md.insert(4, "cancer_type", md["Study"].astype(str))
    md.insert(5, "author_label", md["functional.cluster"].astype(str))
    # per-cell scale of RNA@counts: integer UMI counts, or non-integer (e.g. TPM-like in a full-length study)
    nonint = np.asarray((X != X.floor()).sum(axis=1)).ravel() if hasattr(X, "floor") else None
    if nonint is None:
        Xc = X.tocsr()
        frac = Xc.copy(); frac.data = (frac.data != np.round(frac.data)).astype(np.float32)
        nonint = np.asarray(frac.sum(axis=1)).ravel()
    md["counts_scale"] = np.where(nonint > 0, "non_integer", "integer_umi")
    var, n_dup = bc.unique_var_names(genes)
    vf = set(bc.seurat_var_features(obj, "integrated"))
    a = ad.AnnData(X=X, obs=bc.clean_obs(md), var=pd.DataFrame(index=var))
    a.var["integrated_feature"] = [g in vf for g in genes]
    a.layers["logcounts"] = L
    for k, (arr, rn, cn) in reds.items():
        assert rn == cells
        a.obsm[f"X_{k}"] = np.asarray(arr, dtype=np.float32)
    a.obsm["X_integrated"] = I.toarray().astype(np.float32)
    a.uns["integrated_genes"] = np.array(igenes, dtype=object)
    a.uns["pca_feature_loadings"] = larr.astype(np.float32)
    a.uns["pca_loading_genes"] = np.array(lrn, dtype=object)
    for k, v in prcomp_parts(obj).items():
        a.uns[k] = v
    pal = palette(obj)
    if pal:
        a.uns["functional_cluster_colors"] = pal
    rep = {"dataset": f"ProjecTILs:{name}", "paper_doi": "10.1038/s41467-021-23324-4",
           "figshare_doi": doi, "sources": {Path(path).name: {"url": url, "md5": md5}},
           "seurat_object_version": summ["seurat_version"], "assays": summ["assays"],
           "misc_projecTILs": summ["misc_projecTILs"], "label_column": "functional.cluster",
           "n_integrated_genes": len(igenes), "duplicate_gene_symbols_renamed": n_dup,
           "projectils_package_version_at_staging": "3.7.0 (carmonalab/ProjecTILs master 1159e17)",
           "role": "reference (development source)"}
    grp = "Cohort" if species == "human" else "Study"
    rep["non_integer_count_cells_by_" + grp] = {str(k): int(v) for k, v in
                                               md.loc[md["counts_scale"] == "non_integer", grp].astype(str).value_counts().items()}
    if species == "human":
        rep["cohort_cells"] = {str(k): int(v) for k, v in md["Cohort"].astype(str).value_counts().items()}
    else:
        rep["study_cells"] = {str(k): int(v) for k, v in md["Study"].astype(str).value_counts().items()}
    return bc.write_outputs(a, out, name, rep, ["functional.cluster"])


def main():
    args = bc.cli(__doc__)
    raw = Path(args.raw) / "projectils"
    out = Path(args.out) / "projectils"
    for name, (url, md5, doi, species) in MAPS.items():
        p = bc.download(url, raw / f"{name}.rds", md5)
        convert_one(name, p, url, md5, doi, species, out)


if __name__ == "__main__":
    main()
