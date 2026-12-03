#!/usr/bin/env python
"""Worker B: the CD8 exhausted compartment is ONE population along a continuous transition.

Model class: continuum. A diffusion component is fitted in the same frozen PCA embedding and
taken as the cell's position on a progenitor-to-terminal gradient. Every cell gets the same
label; the cell-level product is the coordinate, not a class.

The contract still demands a `forced_binary_call`. Worker B supplies one at the median of its
coordinate and declares it arbitrary (`forced_cut_is_arbitrary: true`): that declaration is the
worker's scientific claim in machine-readable form, and it is what lets the supervisor compare
the two models cell by cell without pretending they are the same kind of object.

Usage:
    python worker_b_continuum.py --prep PREP.h5ad --out OUTDIR [--pcs 15] [--seed 0]
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
from scipy import stats

import exchange_common as ec

PROGENITOR_MARKERS = ["TCF7", "SLAMF6", "IL7R", "CCR7"]
TERMINAL_MARKERS = ["HAVCR2", "ENTPD1", "TOX", "LAG3"]


def bimodality_coefficient(x):
    """Sarle's bimodality coefficient. > 0.555 (uniform) is the usual flag for bimodality."""
    x = np.asarray(x, float)
    n = len(x)
    g = stats.skew(x)
    k = stats.kurtosis(x, fisher=True)
    return float((g ** 2 + 1) / (k + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pcs", type=int, default=15)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--neighbors", type=int, default=30)
    a = ap.parse_args()

    import anndata as ad
    adata = ad.read_h5ad(a.prep)
    adata = adata[adata.obs["in_population"].to_numpy()].copy()
    X = np.asarray(adata.obsm["X_pca"][:, : a.pcs], dtype=float)
    dc = ec.diffusion_components(X, n_neighbors=a.neighbors, n_comps=5)
    dc1 = np.asarray(dc[:, 0], dtype=float)

    raw = adata.raw.to_adata() if adata.raw is not None else adata
    def mscore(genes):
        g = [x for x in genes if x in raw.var_names]
        if not g:
            return np.zeros(raw.n_obs)
        M = raw[:, g].X
        M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
        return np.asarray(M).mean(1)
    prog = mscore(PROGENITOR_MARKERS) - mscore(TERMINAL_MARKERS)
    if np.corrcoef(dc1, prog)[0, 1] < 0:           # same orientation convention as worker A
        dc1 = -dc1
    u = ec.unit_scale(dc1)
    cut = float(np.median(u))
    call = np.where(u >= cut, "CD8_Tex_continuum_upper_half", "CD8_Tex_continuum_lower_half")

    df = pd.DataFrame({"cell_id": adata.obs_names.astype(str),
                       "label": "CD8_Tex_continuum",
                       "model_type": "continuum",
                       "score": u,
                       "confidence": 1.0,
                       "forced_binary_call": call})
    meta = {
        "model_type": "continuum",
        "model_name": "diffusion component 1 (scanpy diffmap, %d neighbours) on PCA[:%d]" % (a.neighbors, a.pcs),
        "population": "CD8 exhausted compartment of GSE156728 (Zheng c11/c12/c13/c14), development split",
        "axis_description": "diffusion component 1, unit-scaled, oriented so that higher = more "
                            "progenitor-like (TCF7/SLAMF6/IL7R/CCR7 minus HAVCR2/ENTPD1/TOX/LAG3)",
        "forced_cut": cut,
        "forced_cut_is_arbitrary": True,
        "forced_cut_rationale": "the median of the coordinate. This model asserts no boundary exists; "
                                "the median is reported only so the two submissions can be compared "
                                "cell by cell, and no claim rests on it.",
        "evidence_for_model_class": {
            "bimodality_coefficient": round(bimodality_coefficient(u), 4),
            "bimodality_coefficient_uniform_reference": 0.555,
            "skew": round(float(stats.skew(u)), 4),
            "excess_kurtosis": round(float(stats.kurtosis(u, fisher=True)), 4),
            "spearman_coordinate_vs_progenitor_score": round(
                float(stats.spearmanr(u, prog).statistic), 4),
            "note": "confidence is 1.0 for every cell because a one-population model assigns the "
                    "only available label with certainty. That is a property of the model class, "
                    "not evidence for it.",
        },
        "input_sha256": ec.sha256_file(a.prep), "seed": a.seed, "n_cells": int(len(df)),
        "n_pcs_used": a.pcs,
    }
    p = ec.write_assignment(df, meta, a.out)
    print(json.dumps({"assignments": p, "forced_cut": cut,
                      "bimodality_coefficient": meta["evidence_for_model_class"]["bimodality_coefficient"],
                      "spearman_vs_progenitor": meta["evidence_for_model_class"][
                          "spearman_coordinate_vs_progenitor_score"]}, indent=2))


if __name__ == "__main__":
    main()
