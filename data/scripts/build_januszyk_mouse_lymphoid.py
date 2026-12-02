"""Mouse lymphoid tier from the Januszyk et al. 2026 mouse TME atlas (Zenodo 10.5281/zenodo.23029384).
Output: <out>/mouse/januszyk_mouse_lymphoid_full.h5ad -- all cells with cellType_fine_abbr == 'Lym'
(raw counts float32 CSR cells x genes, gzip; obs = deposited metadata; obsm = full-atlas Harmony and UMAP).
Usage: python build_januszyk_mouse_lymphoid.py --zenodo DIR --out DIR [--block 200000]"""
import argparse, os, time, numpy as np, pandas as pd, h5py, scipy.sparse as sp, anndata as ad
from anndata.io import write_elem, sparse_dataset
import pyarrow.csv as pacsv
ap = argparse.ArgumentParser(); ap.add_argument("--zenodo", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--block", type=int, default=200_000); a = ap.parse_args(); Z = a.zenodo; t0 = time.time()
log = lambda *m: print(f"[{time.time()-t0:7.0f}s]", *m, flush=True)
meta = pd.read_csv(f"{Z}/tme_atlas_mouse_metadata.csv.gz", engine="pyarrow")
bc = pd.read_csv(f"{Z}/tme_atlas_mouse_barcodes.txt.gz", header=None)[0].astype(str).values
assert len(bc) == len(meta) and (meta.barcode.astype(str).values == bc).all()
genes = pd.read_csv(f"{Z}/tme_atlas_mouse_features.txt.gz", header=None, sep="\t")[0].astype(str).values
sel = np.flatnonzero((meta.cellType_fine_abbr == "Lym").fillna(False).values); log("mouse lymphoid", len(sel))
def emb(fn):
    tb = pacsv.read_csv(fn).to_pandas(); assert (tb.iloc[:, 0].astype(str).values == bc).all()
    return tb.iloc[sel, 1:].to_numpy(np.float32), list(tb.columns[1:])
harm, hc = emb(f"{Z}/tme_atlas_mouse_harmony.full.csv.gz"); umap, uc = emb(f"{Z}/tme_atlas_mouse_full.umap.harmony.csv.gz")
obs = meta.iloc[sel].copy(); obs.index = obs.barcode.astype(str).values; obs = obs.drop(columns="barcode")
for c in obs.columns:
    if obs[c].dtype == object: obs[c] = obs[c].astype("category")
var = pd.DataFrame(index=genes); assert var.index.is_unique
out = f"{a.out}/mouse/januszyk_mouse_lymphoid_full.h5ad"; os.makedirs(os.path.dirname(out), exist_ok=True)
uns = {"source": "Januszyk et al. 2026 Nature, doi 10.1038/s41586-026-11270-4; Zenodo 10.5281/zenodo.23029384 (CC0)",
       "species": "mouse", "X": "raw counts (float32)", "harmony_columns": hc, "umap_columns": uc,
       "note_embeddings": "deposited FULL-atlas embeddings, not lineage-specific"}
ad.AnnData(obs=obs, var=var, obsm={"X_harmony_full": harm, "X_umap_full": umap}, uns=uns).write_h5ad(out)
M = h5py.File(f"{Z}/tme_atlas_mouse_counts.h5", "r")["matrix"]
shape = tuple(int(x) for x in M["shape"][:]); assert shape == (len(genes), len(bc)), shape
assert (M["features"]["name"].asstr()[:] == genes).all()
indptr = M["indptr"][:].astype(np.int64); D, I = M["data"], M["indices"]
kw = dict(compression="gzip", compression_opts=4, chunks=(1 << 20,)); first = True; written = 0
with h5py.File(out, "r+") as f:
    for b0 in range(0, len(bc), a.block):
        b1 = min(b0 + a.block, len(bc)); s0, s1 = np.searchsorted(sel, [b0, b1])
        if s1 == s0: continue
        lo, hi = indptr[b0], indptr[b1]
        blk = sp.csr_matrix((D[lo:hi].astype(np.float32), I[lo:hi].astype(np.int32), indptr[b0:b1 + 1] - lo), shape=(b1 - b0, shape[0]))
        sub = blk[sel[s0:s1] - b0]; sub.sort_indices()
        sub.indptr = sub.indptr.astype(np.int64)  # >2^31 nnz possible across blocks: indptr must be 64-bit from the first write
        if first: write_elem(f, "X", sub, dataset_kwargs=kw); first = False
        else: sparse_dataset(f["X"]).append(sub)
        written += sub.shape[0]
assert written == len(sel); log("DONE", out, written)
