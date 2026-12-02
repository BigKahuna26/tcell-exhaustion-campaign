"""Build the hackathon data tiers from the Januszyk et al. 2026 human TME atlas (Zenodo 10.5281/zenodo.23029384).

Inputs (in --zenodo): tme_atlas_human_counts.h5 (decompressed, 10x HDF5, genes x cells), *_barcodes.txt.gz,
*_features.txt.gz, *_metadata.csv.gz, *_harmony.full.csv.gz, *_full.umap.harmony.csv.gz; --split januszyk_split_v1.csv.
Outputs (in --out):
  full/januszyk_human_lymphoid_full.h5ad          all annotated lymphoid cells (cellType_fine_abbr == 'Lym')
  full/januszyk_human_tme_nonlymphoid_full.h5ad   annotated myeloid, fibroblast, endothelial, mural, nerve cells  (--pass tme)
  intermediate/januszyk_human_cd8_intermediate.h5ad   all CD8 T cells
  small/januszyk_human_lymphoid_small.h5ad        ~30k stratified lymphoid cells from DEVELOPMENT studies only
X = raw integer counts (float32), CSR cells x genes, gzip. obs = deposited metadata + split; obsm = X_harmony_full, X_umap_full.
Usage: python build_januszyk_tiers.py --zenodo DIR --split CSV --out DIR --pass lymphoid|tme [--block 200000]
"""
import argparse, os, time, gzip, numpy as np, pandas as pd, h5py, scipy.sparse as sp, anndata as ad
from anndata.io import write_elem, sparse_dataset
import pyarrow.csv as pacsv

ap = argparse.ArgumentParser()
ap.add_argument("--zenodo", required=True); ap.add_argument("--split", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--pass", dest="which", choices=["lymphoid", "tme"], required=True)
ap.add_argument("--block", type=int, default=200_000); ap.add_argument("--small_n", type=int, default=30_000)
ap.add_argument("--seed", type=int, default=20261207)
a = ap.parse_args(); Z = a.zenodo; t0 = time.time()
log = lambda *m: print(f"[{time.time()-t0:7.0f}s]", *m, flush=True)

# ---- metadata, barcodes, features -------------------------------------------------------
cat = ['sample','study','organ','cancer','site','cellType_fine','cellType_fine_abbr','sorting','clinical_stage','treatment_response']
meta = pd.read_csv(f"{Z}/tme_atlas_human_metadata.csv.gz", engine="pyarrow", dtype={c: "string" for c in cat})
bc = pd.read_csv(f"{Z}/tme_atlas_human_barcodes.txt.gz", header=None)[0].astype(str).values
assert len(bc) == len(meta) and (meta.barcode.values == bc).all(), "metadata rows do not match barcode order"
feat = pd.read_csv(f"{Z}/tme_atlas_human_features.txt.gz", header=None, sep="\t")
log("metadata", meta.shape, "features", feat.shape)
split = pd.read_csv(a.split)
srole = dict(zip(split.study, split.study_role)); held = set(split.loc[split.split == "validation_cancer", "cancer"])
def cell_split(s, c):
    if srole.get(s, "development") == "development": return "development"
    return "validation_cancer" if c in held else "validation_study"
meta["split"] = [cell_split(s, c) for s, c in zip(meta.study, meta.cancer)]

if a.which == "lymphoid":
    sel = np.flatnonzero((meta.cellType_fine_abbr == "Lym").fillna(False).values)
    tiers = {"full": f"{a.out}/full/januszyk_human_lymphoid_full.h5ad"}
else:
    sel = np.flatnonzero(meta.cellType_fine_abbr.isin(["Myl","Fib","End","Mur","Ner"]).fillna(False).values)
    tiers = {"full": f"{a.out}/full/januszyk_human_tme_nonlymphoid_full.h5ad"}
log(a.which, "cells selected:", len(sel))

# ---- embeddings (only selected rows kept) ------------------------------------------------
def load_emb(fn, prefix):
    tb = pacsv.read_csv(fn).to_pandas()
    assert (tb.iloc[:, 0].astype(str).values == bc).all(), f"{fn} row order differs from barcodes"
    return tb.iloc[sel, 1:].to_numpy(np.float32), list(tb.columns[1:])
harm, hcols = load_emb(f"{Z}/tme_atlas_human_harmony.full.csv.gz", "harmony"); log("harmony", harm.shape)
umap, ucols = load_emb(f"{Z}/tme_atlas_human_full.umap.harmony.csv.gz", "umap"); log("umap", umap.shape)

obs = meta.iloc[sel].copy(); obs.index = obs.barcode.values; obs = obs.drop(columns="barcode")
for c in cat + ["split"]: obs[c] = obs[c].astype("category")
genes = feat[0].astype(str).values
h5genes = None
var = pd.DataFrame(index=genes)
assert var.index.is_unique, "duplicate gene names"
if feat.shape[1] > 1: var["gene_symbol"] = feat[1].astype(str).values
var.index.name = None

# small + intermediate subsets (lymphoid pass only); positions are within `sel`
pos_cd8 = pos_small = None
if a.which == "lymphoid":
    is_cd8 = obs.cellType_fine.astype(str).str.contains("CD8").values
    pos_cd8 = np.flatnonzero(is_cd8)
    rng = np.random.default_rng(a.seed)
    dev = obs.split.values == "development"
    # 2/3 CD8 (stratified by cancer x CD8 label), 1/3 other lymphoid (stratified by cancer x label), development only
    def strat(mask, n):
        df = obs.loc[mask, ["cancer", "cellType_fine"]].astype(str); idx = np.flatnonzero(mask)
        g = df.groupby(["cancer", "cellType_fine"]).indices; per = max(1, n // len(g)); pick = []
        for k, ii in g.items(): pick += list(rng.choice(idx[ii], min(per, len(ii)), replace=False))
        pick = np.array(pick)
        if len(pick) > n: pick = rng.choice(pick, n, replace=False)
        return np.sort(pick)
    pos_small = np.sort(np.concatenate([strat(dev & is_cd8, 2 * a.small_n // 3), strat(dev & ~is_cd8, a.small_n // 3)]))
    tiers["intermediate"] = f"{a.out}/intermediate/januszyk_human_cd8_intermediate.h5ad"
    tiers["small"] = f"{a.out}/small/januszyk_human_lymphoid_small.h5ad"
    log("intermediate CD8:", len(pos_cd8), "small:", len(pos_small))
for p in tiers.values(): os.makedirs(os.path.dirname(p), exist_ok=True)

# ---- write full-tier skeleton (no X), then stream X -------------------------------------
full = tiers["full"]
uns = {"source": "Januszyk et al. 2026 Nature, doi 10.1038/s41586-026-11270-4; Zenodo 10.5281/zenodo.23029384 (CC0)",
       "X": "raw counts from tme_atlas_human_counts.h5 (float32)", "split_file": os.path.basename(a.split),
       "harmony_columns": hcols, "umap_columns": ucols,
       "note_embeddings": "Harmony and UMAP are the deposited FULL-atlas embeddings, not the lineage-specific embeddings shown in Fig 2d-i"}
ad.AnnData(obs=obs, var=var, obsm={"X_harmony_full": harm, "X_umap_full": umap}, uns=uns).write_h5ad(full)
log("skeleton written", full)

h = h5py.File(f"{Z}/tme_atlas_human_counts.h5", "r"); M = h["matrix"]
shape = tuple(M["shape"][:]); assert shape == (len(feat), len(bc)), (shape, len(feat), len(bc))
indptr = M["indptr"][:].astype(np.int64); D, I = M["data"], M["indices"]
assert (M["features"]["name"].asstr()[:] == genes).all(), "features file differs from h5 feature names"
assert (M["barcodes"].asstr()[:1000] == bc[:1000]).all() and (M["barcodes"].asstr()[-1000:] == bc[-1000:]).all(), "h5 barcodes differ"
log("matrix", shape, "nnz", indptr[-1], "dtype", D.dtype)
kw = dict(compression="gzip", compression_opts=4, chunks=(1 << 20,))
keep_cd8, keep_small = [], []
sel_set_blocks = np.searchsorted(sel, np.arange(0, len(bc) + a.block, a.block))
first = True; written = 0
with h5py.File(full, "r+") as out:
    for b0 in range(0, len(bc), a.block):
        b1 = min(b0 + a.block, len(bc)); s0, s1 = np.searchsorted(sel, [b0, b1])
        if s1 == s0: continue
        lo, hi = indptr[b0], indptr[b1]
        blk = sp.csr_matrix((D[lo:hi].astype(np.float32), I[lo:hi].astype(np.int32), (indptr[b0:b1 + 1] - lo).astype(np.int64)), shape=(b1 - b0, shape[0]))
        sub = blk[sel[s0:s1] - b0]; sub.sort_indices()
        sub.indptr = sub.indptr.astype(np.int64)  # >2^31 nnz possible across blocks: indptr must be 64-bit from the first write
        if first: write_elem(out, "X", sub, dataset_kwargs=kw); first = False
        else: sparse_dataset(out["X"]).append(sub)
        written += sub.shape[0]
        if pos_cd8 is not None:
            rows = np.arange(s0, s1)
            m = np.isin(rows, pos_cd8); keep_cd8.append(sub[m]) if m.any() else None
            m = np.isin(rows, pos_small); keep_small.append(sub[m]) if m.any() else None
        if (b0 // a.block) % 5 == 0: log(f"cells {b1:,}/{len(bc):,}  written {written:,}/{len(sel):,}")
assert written == len(sel)
log("full X done", written)

def write_sub(path, pos, blocks):
    X = sp.vstack(blocks).tocsr(); assert X.shape[0] == len(pos)
    A = ad.AnnData(X=X, obs=obs.iloc[pos].copy(), var=var, uns=uns,
                   obsm={"X_harmony_full": harm[pos], "X_umap_full": umap[pos]})
    A.obs = A.obs.apply(lambda c: c.cat.remove_unused_categories() if hasattr(c, "cat") else c)
    A.write_h5ad(path, compression="gzip"); log("wrote", path, A.shape)
if pos_cd8 is not None:
    write_sub(tiers["intermediate"], pos_cd8, keep_cd8); write_sub(tiers["small"], pos_small, keep_small)
log("DONE")
