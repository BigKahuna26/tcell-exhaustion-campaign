"""JANUSZYK-LABEL baseline: the published three-state CD8 annotation applied to new cells. PCA (50 PCs, 2,000 HVGs,
log1p CP10k, scaled) fitted on 50,000 Januszyk DEVELOPMENT CD8 cells; evaluation cells projected; kNN (k = 30) vote of
the published labels mapped GZMB+ -> tex, GZMK+ -> memory, ISG15+ -> isg. By construction it never calls tpex.
p_* = neighbour fractions; tex_score = fraction of GZMB+ neighbours; embedding = projected PCs.
Usage: python januszyk_transfer.py --data $TCELL_DATA --pred DIR"""
import argparse, os, numpy as np, pandas as pd, anndata as ad, scanpy as sc
from sklearn.neighbors import NearestNeighbors
import sys as _sys; _sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CANON, EVAL_SETS, eval_path, write, lognorm
ap = argparse.ArgumentParser(); ap.add_argument("--data"); ap.add_argument("--pred"); a = ap.parse_args()
rng = np.random.default_rng(20261207)
J = ad.read_h5ad(os.path.join(a.data, "januszyk2026", "intermediate", "januszyk_human_cd8_intermediate.h5ad"), backed="r")
dev = np.flatnonzero(J.obs["split"].astype(str).values == "development"); pick = np.sort(rng.choice(dev, 50000, replace=False))
R = J[pick].to_memory(); R.X = lognorm(R)
sc.pp.highly_variable_genes(R, n_top_genes=2000, batch_key="study" if R.obs.study.nunique() > 1 else None)
hv = R.var_names[R.var.highly_variable]; R = R[:, hv].copy()
mu = np.asarray(R.X.mean(0)).ravel(); sd = np.sqrt(np.asarray(R.X.multiply(R.X).mean(0)).ravel() - mu ** 2); sd[sd == 0] = 1
Xr = (R.X.toarray() - mu) / sd
U, Sv, Vt = np.linalg.svd(Xr - Xr.mean(0), full_matrices=False); comp = Vt[:50]; cen = Xr.mean(0)
pcs_ref = (Xr - cen) @ comp.T
lab = R.obs["cellType_fine"].astype(str).map({"Lym T CD8+/GZMB+": "tex", "Lym T CD8+/GZMK+": "memory", "Lym T CD8+/ISG15+": "isg"}).values
nn = NearestNeighbors(n_neighbors=30).fit(pcs_ref)
for s in EVAL_SETS:
    A = ad.read_h5ad(eval_path(a.data, s)); X = lognorm(A)
    g = pd.Index(A.var_names.astype(str)); cols = [g.get_loc(x) if x in g else -1 for x in hv]
    Q = np.zeros((A.n_obs, len(hv)), np.float32); ok = [i for i, c in enumerate(cols) if c >= 0]
    Q[:, ok] = X[:, [cols[i] for i in ok]].toarray()
    pcs = (((Q - mu) / sd) - cen) @ comp.T
    _, nb = nn.kneighbors(pcs); L = lab[nb]
    P = np.stack([(L == c).mean(1) for c in CANON], 1)
    st = np.array(CANON)[P.argmax(1)]
    write(a.pred, s, A, state=st, probs=P, tex=(L == "tex").mean(1), emb=pcs)
    print(s, A.n_obs, "genes matched %d/%d" % (len(ok), len(hv)), pd.Series(st).value_counts().to_dict(), flush=True)
