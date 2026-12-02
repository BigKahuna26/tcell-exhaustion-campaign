"""Shared I/O for baseline methods: iterate evaluation inputs, normalise, write predictions in the contract format."""
import os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
CANON = ["naive", "memory", "effector", "trm", "tpex", "tex", "isg", "proliferating", "mait", "other"]
EVAL_SETS = ["zheng_val", "zheng_val_d50", "zheng_val_d25", "zheng_chol_ss2", "cha_mix", "cha_mix_d50", "cha_mix_d25",
             "cha_all", "zhang_mix", "januszyk_heldout"]          # benchmark v2
EMBED_SETS = ["januszyk_heldout", "cha_all"]
# Literature panels (analyst-supplied; frozen before any validation output was seen)
PANELS = {
    "naive": ["CCR7", "SELL", "LEF1", "TCF7", "MAL"],
    "memory": ["IL7R", "GPR183", "CD27", "CD28", "GZMK"],
    "effector": ["CX3CR1", "FGFBP2", "GZMH", "KLRG1", "GNLY", "PRF1"],
    "trm": ["ZNF683", "ITGAE", "CXCR6", "ITGA1"],
    "prog": ["TCF7", "SLAMF6", "IL7R", "SELL", "LEF1", "XCL1", "CD27", "CD28"],
    "term": ["HAVCR2", "ENTPD1", "TOX", "EOMES", "GZMB", "PRF1", "LAG3", "TIGIT", "CXCL13", "LAYN", "PDCD1"],
    "isg": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "IFI6"],
    "prolif": ["MKI67", "TOP2A", "STMN1", "TUBB", "CENPF"],
    "mait": ["SLC4A10", "KLRB1", "ZBTB16", "RORC"],
}


def lognorm(A):
    X = sp.csr_matrix(A.X, dtype=np.float32); lib = np.asarray(X.sum(1)).ravel(); lib[lib == 0] = 1
    X = sp.diags(1e4 / lib) @ X; X.data = np.log1p(X.data); return sp.csr_matrix(X)


def module_scores(A, X=None, panels=PANELS):
    X = lognorm(A) if X is None else X
    genes = pd.Index(A.var_names.astype(str)); out = {}
    for k, g in panels.items():
        idx = [genes.get_loc(x) for x in g if x in genes]
        out[k] = np.asarray(X[:, idx].mean(1)).ravel() if idx else np.zeros(A.n_obs)
    return pd.DataFrame(out, index=A.obs_names)


def eval_path(data, s):
    return os.path.join(data, "benchmarks", "eval", s + ".h5ad")


def write(pred_dir, s, A, state=None, probs=None, tex=None, emb=None):
    os.makedirs(pred_dir, exist_ok=True)
    df = pd.DataFrame({"cell_id": A.obs_names.astype(str)})
    if state is not None: df["state"] = state
    if probs is not None:
        for j, c in enumerate(CANON): df["p_" + c] = probs[:, j]
    if tex is not None: df["tex_score"] = tex
    df.to_parquet(os.path.join(pred_dir, s + ".parquet"), index=False)
    if emb is not None and s in EMBED_SETS:
        np.save(os.path.join(pred_dir, s + "_embedding.npy"), np.asarray(emb, dtype=np.float32))
