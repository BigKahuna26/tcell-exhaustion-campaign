#!/usr/bin/env python
"""Regression tests for benchmarks/interaction_layers.py.

Every case here exists because the behaviour it checks was once wrong in a way that produced
plausible numbers rather than an error.
"""
import os
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import interaction_layers as IL  # noqa: E402

FAIL = 0


def check(name, cond, detail=""):
    global FAIL
    print("%-4s %s%s" % ("ok" if cond else "FAIL", name, "" if cond else "   " + str(detail)))
    if not cond:
        FAIL += 1


def _toy(seed=0, n_cells=400, n_genes=300):
    import anndata as ad
    rng = np.random.default_rng(seed)
    X = sp.csr_matrix(rng.poisson(0.6, size=(n_cells, n_genes)).astype(float))
    obs = pd.DataFrame({"donor": rng.choice(["d1", "d2", "d3"], n_cells),
                        "subset": rng.choice(["A", "B"], n_cells)})
    var = pd.DataFrame(index=[f"G{i}" for i in range(n_genes)])
    return ad.AnnData(X=X, obs=obs, var=var)


def test_pseudobulk_genes_is_a_column_selection_only():
    """`genes=` must not change the CP10K denominator.

    It used to: the matrix was subset before the library size was summed, so a focused panel
    renormalised every value against that panel. Measured on real data at the time, a 36-gene
    list vs the full 11,247-gene universe moved TOX from +1.999 to +0.484 and REVERSED the sign
    of STAT3 (+1.783 to -0.879), turning a population that survives its controls into an
    apparent refutation. Nothing raised; the wrong numbers were simply smaller.
    """
    A = _toy()
    panel = [f"G{i}" for i in range(12)]
    full, _ = IL.pseudobulk(A, "donor", "subset")
    sub, _ = IL.pseudobulk(A, "donor", "subset", genes=panel)
    ref = full[panel].loc[sub.index]
    check("pseudobulk(genes=) equals the full call sliced",
          np.allclose(sub.values, ref.values),
          "max abs diff %.6g" % float(np.abs(sub.values - ref.values).max()))
    check("pseudobulk(genes=) returns exactly the requested columns",
          list(sub.columns) == panel)


def test_pseudobulk_detection_fraction_tracks_the_same_genes():
    A = _toy(seed=1)
    panel = [f"G{i}" for i in range(5)]
    full, info_f = IL.pseudobulk(A, "donor", "subset")
    sub, info_s = IL.pseudobulk(A, "donor", "subset", genes=panel)
    df, ds = info_f.attrs["detect"], info_s.attrs["detect"]
    check("detection fraction is subset-invariant too",
          np.allclose(ds.values, df[panel].loc[ds.index].values))


def test_min_cells_drops_small_groups():
    A = _toy(seed=2)
    pb, info = IL.pseudobulk(A, "donor", "subset", min_cells=10_000)
    check("min_cells larger than every group yields no rows", len(pb) == 0 and len(info) == 0)


if __name__ == "__main__":
    test_pseudobulk_genes_is_a_column_selection_only()
    test_pseudobulk_detection_fraction_tracks_the_same_genes()
    test_min_cells_drops_small_groups()
    n = 4
    print("\n%d/%d checks passed" % (n - FAIL, n))
    sys.exit(1 if FAIL else 0)
