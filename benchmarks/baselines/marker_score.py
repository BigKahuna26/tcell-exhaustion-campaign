"""MARKER-SCORE baseline: literature panel module scores (common.PANELS, mean log1p CP10k); nearest-centroid calls with
centroids from the Zheng 2021 DEVELOPMENT split (canonical labels); p_* = softmax(-distance); tex_score = term - prog;
embedding = z-scored module scores. No parameter is tuned on validation data.
Usage: python marker_score.py --data $TCELL_DATA --pred DIR"""
import argparse, os, numpy as np, pandas as pd, anndata as ad
import sys as _sys; _sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CANON, EVAL_SETS, eval_path, write, module_scores
ap = argparse.ArgumentParser(); ap.add_argument("--data"); ap.add_argument("--pred"); a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__))
cm = pd.read_csv(os.path.join(here, "..", "canonical_maps.csv")); m = cm[cm.dataset == "GSE156728"].set_index("author_label").canonical
dev = ad.read_h5ad(os.path.join(a.data, "benchmarks", "GSE156728", "GSE156728_CD8T_development.h5ad"))
S = module_scores(dev); y = dev.obs["meta.cluster"].astype(str).map(m).values
mu, sd = S.mean(), S.std().replace(0, 1); Z = (S - mu) / sd
cent = Z.groupby(y).mean().reindex(CANON)            # 'proliferating' absent in Zheng dev -> its centroid is NaN
del dev
for s in EVAL_SETS:
    A = ad.read_h5ad(eval_path(a.data, s)); Sz = (module_scores(A) - mu) / sd
    d = np.stack([np.sqrt(((Sz.values - cent.loc[c].values) ** 2).sum(1)) if cent.loc[c].notna().all()
                  else np.full(A.n_obs, np.inf) for c in CANON], 1)
    logit = -d; logit -= logit.max(1, keepdims=True); P = np.exp(logit); P /= P.sum(1, keepdims=True)
    st = np.array(CANON)[P.argmax(1)]
    write(a.pred, s, A, state=st, probs=P, tex=(Sz["term"] - Sz["prog"]).values, emb=Sz.values)
    print(s, A.n_obs, pd.Series(st).value_counts().head(4).to_dict(), flush=True)
