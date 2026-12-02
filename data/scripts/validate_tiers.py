"""Validate a data tier h5ad against the decompressed source matrix.
Checks: (1) n cells and per-label counts equal the metadata selection; (2) total nnz equals the source nnz of
those cells; (3) 300 random cells' count vectors are identical to the source columns; (4) marker sanity:
mean log1p(CP10k) of given genes per label; (5) md5 of the file. Prints JSON.
Usage: python validate_tiers.py --h5ad F --src H5 --meta CSVGZ --label cellType_fine --markers G1,G2 [--labels-like PAT]"""
import argparse, json, hashlib, numpy as np, pandas as pd, h5py, anndata as ad, scipy.sparse as sp
ap = argparse.ArgumentParser(); ap.add_argument("--h5ad"); ap.add_argument("--src"); ap.add_argument("--meta")
ap.add_argument("--label", default="cellType_fine"); ap.add_argument("--markers", default=""); ap.add_argument("--seed", type=int, default=0)
a = ap.parse_args(); out = {"file": a.h5ad}
A = ad.read_h5ad(a.h5ad, backed="r"); out["shape"] = list(A.shape)
meta = pd.read_csv(a.meta, engine="pyarrow", usecols=["barcode", a.label])
pos = pd.Series(np.arange(len(meta)), index=meta.barcode.astype(str).values)
idx = pos.reindex(A.obs_names).values; out["all_barcodes_found"] = bool(~np.isnan(idx).any()); idx = idx.astype(np.int64)
out["obs_order_monotonic"] = bool((np.diff(idx) > 0).all())
lab_meta = meta[a.label].iloc[idx].astype(str).values
out["labels_match_metadata"] = bool((lab_meta == A.obs[a.label].astype(str).values).all())
out["label_counts"] = A.obs[a.label].astype(str).value_counts().to_dict()
M = h5py.File(a.src, "r")["matrix"]; ip = M["indptr"][:].astype(np.int64)
src_nnz = int(np.diff(ip)[idx].sum())
with h5py.File(a.h5ad, "r") as f:
    tier_nnz = int(f["X"]["indptr"][-1]); out["indptr_dtype"] = str(f["X"]["indptr"].dtype)
out["nnz_tier"] = tier_nnz; out["nnz_source"] = src_nnz; out["nnz_equal"] = tier_nnz == src_nnz
rng = np.random.default_rng(a.seed); pick = np.sort(rng.choice(A.n_obs, min(300, A.n_obs), replace=False))
X = A.X[pick]; X = X.toarray() if sp.issparse(X) else np.asarray(X); bad = 0
for k, r in enumerate(pick):
    c = idx[r]; lo, hi = ip[c], ip[c + 1]; v = np.zeros(A.n_vars, np.float32)
    v[M["indices"][lo:hi].astype(np.int64)] = M["data"][lo:hi]
    bad += int(not np.array_equal(v, X[k]))
out["random_cells_checked"] = len(pick); out["random_cells_mismatched"] = bad
if a.markers:
    genes = [g for g in a.markers.split(",") if g in A.var_names]
    gi = [A.var_names.get_loc(g) for g in genes]
    sub = rng.choice(A.n_obs, min(60000, A.n_obs), replace=False); sub.sort()
    Xs = A.X[sub]; Xs = sp.csr_matrix(Xs)
    lib = np.asarray(Xs.sum(1)).ravel(); Xg = Xs[:, gi].toarray() / lib[:, None] * 1e4; Xg = np.log1p(Xg)
    df = pd.DataFrame(Xg, columns=genes); df["label"] = A.obs[a.label].astype(str).values[sub]
    out["marker_means_log1p_cp10k"] = df.groupby("label").mean().round(3).to_dict(orient="index")
h = hashlib.md5()
with open(a.h5ad, "rb") as fh:
    for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
out["md5"] = h.hexdigest()
print(json.dumps(out, indent=1))
