#!/usr/bin/env python
"""Worker A: the CD8 exhausted compartment contains TWO discrete subsets.

Model class: partition. A two-component Gaussian mixture is fitted in the frozen PCA embedding
of the compartment; every cell gets a hard label and the posterior of that label as its
confidence. Model selection over k = 1..6 by BIC is the worker's own evidence for discreteness.

The published Zheng meta.cluster labels are NOT used to fit anything. They define which cells
enter the compartment, and the supervisor may use them afterwards as an optional interpretive
comparison. Component naming uses TCF7 expression only to pick which component is called
progenitor-like; it does not affect the partition.

Usage:
    python worker_a_split.py --prep PREP.h5ad --out OUTDIR [--pcs 15] [--seed 0]
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

import exchange_common as ec

# Progenitor-exhausted marker definition used ONLY to name the two components (Masopust 2026
# Box 2 style: TCF7+ SLAMF6+ PDCD1-int, terminal = TOX+ HAVCR2+ ENTPD1+). Naming does not change
# the partition; the supervisor is told which direction was used.
PROGENITOR_MARKERS = ["TCF7", "SLAMF6", "IL7R", "CCR7"]
TERMINAL_MARKERS = ["HAVCR2", "ENTPD1", "TOX", "LAG3"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pcs", type=int, default=15)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--kmax", type=int, default=6)
    a = ap.parse_args()

    import anndata as ad
    adata = ad.read_h5ad(a.prep)
    adata = adata[adata.obs["in_population"].to_numpy()].copy()
    X = np.asarray(adata.obsm["X_pca"][:, : a.pcs], dtype=float)

    bic = {}
    for k in range(1, a.kmax + 1):
        gm = GaussianMixture(n_components=k, covariance_type="full", random_state=a.seed,
                             n_init=3, max_iter=500).fit(X)
        bic[k] = float(gm.bic(X))
    best_k = int(min(bic, key=bic.get))

    gm2 = GaussianMixture(n_components=2, covariance_type="full", random_state=a.seed,
                          n_init=10, max_iter=1000).fit(X)
    post = gm2.predict_proba(X)
    comp = post.argmax(1)

    # Name the components by progenitor marker score (log-normalised expression from .raw).
    raw = adata.raw.to_adata() if adata.raw is not None else adata
    def mscore(genes):
        g = [x for x in genes if x in raw.var_names]
        if not g:
            return np.zeros(raw.n_obs)
        M = raw[:, g].X
        M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
        return np.asarray(M).mean(1)
    prog = mscore(PROGENITOR_MARKERS) - mscore(TERMINAL_MARKERS)
    prog_comp = int(np.argmax([prog[comp == c].mean() for c in (0, 1)]))
    names = {prog_comp: "CD8_Tex_progenitor_like", 1 - prog_comp: "CD8_Tex_terminal_like"}
    label = np.array([names[c] for c in comp])

    w, groups = ec.lda_axis(X, comp)
    proj = X @ w
    if np.corrcoef(proj, prog)[0, 1] < 0:          # orient: higher score = more progenitor-like
        w, proj = -w, -proj
    score = ec.unit_scale(proj)

    df = pd.DataFrame({"cell_id": adata.obs_names.astype(str),
                       "label": label,
                       "model_type": "partition",
                       "score": score,
                       "confidence": post.max(1),
                       "forced_binary_call": label})
    meta = {
        "model_type": "partition", "model_name": "GaussianMixture(k=2, full) on PCA[:%d]" % a.pcs,
        "population": "CD8 exhausted compartment of GSE156728 (Zheng c11/c12/c13/c14), development split",
        "axis_description": "Fisher discriminant between the two fitted components, unit-scaled; "
                            "higher = more progenitor-like (TCF7/SLAMF6/IL7R/CCR7 minus HAVCR2/ENTPD1/TOX/LAG3)",
        "forced_cut": "the mixture's own decision boundary (posterior 0.5)",
        "forced_cut_is_arbitrary": False,
        "forced_cut_rationale": "the boundary is the model's parameter, not a post hoc choice",
        "evidence_for_model_class": {
            "bic_by_k": bic, "best_k_by_bic": best_k,
            "bic_k1_minus_k2": round(bic[1] - bic[2], 1),
            "n_high_confidence_cells": int((post.max(1) > 0.9).sum()),
            "fraction_high_confidence": round(float((post.max(1) > 0.9).mean()), 4),
            "component_sizes": {names[c]: int((comp == c).sum()) for c in (0, 1)},
        },
        "input_sha256": ec.sha256_file(a.prep), "seed": a.seed, "n_cells": int(len(df)),
        "n_pcs_used": a.pcs,
        "markers_used_for_naming_only": {"progenitor": PROGENITOR_MARKERS, "terminal": TERMINAL_MARKERS},
    }
    p = ec.write_assignment(df, meta, a.out)
    np.save(os.path.join(a.out, "lda_axis.npy"), w)
    print(json.dumps({"assignments": p, "best_k_by_bic": best_k, "bic": bic,
                      "component_sizes": meta["evidence_for_model_class"]["component_sizes"],
                      "fraction_high_confidence": meta["evidence_for_model_class"]["fraction_high_confidence"]},
                     indent=2))


if __name__ == "__main__":
    main()
