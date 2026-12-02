"""FLOOR baseline: calls drawn from the canonical-state prior of the Zheng 2021 DEVELOPMENT split; random tex score and
embedding. Any method must clear this on every criterion. Usage: python prior_random.py --data $TCELL_DATA --pred DIR"""
import argparse, os, numpy as np, pandas as pd, anndata as ad
import sys as _sys; _sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CANON, EVAL_SETS, eval_path, write
ap = argparse.ArgumentParser(); ap.add_argument("--data"); ap.add_argument("--pred"); a = ap.parse_args()
here = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(20261207)
cm = pd.read_csv(os.path.join(here, "..", "canonical_maps.csv"))
dev = ad.read_h5ad(os.path.join(a.data, "benchmarks", "GSE156728", "GSE156728_CD8T_development.h5ad"), backed="r")
lab = dev.obs["meta.cluster"].astype(str).map(cm[cm.dataset == "GSE156728"].set_index("author_label").canonical)
prior = lab.value_counts(normalize=True).reindex(CANON).fillna(0).values
for s in EVAL_SETS:
    A = ad.read_h5ad(eval_path(a.data, s), backed="r"); n = A.n_obs
    st = rng.choice(CANON, n, p=prior); P = np.tile(prior, (n, 1))
    write(a.pred, s, A, state=st, probs=P, tex=rng.random(n), emb=rng.normal(size=(n, 10)))
    print(s, n, flush=True)
