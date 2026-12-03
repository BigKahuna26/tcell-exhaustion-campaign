"""GRNBoost2 without dask.distributed.

The sandbox forbids binding sockets, so arboreto's LocalCluster cannot start.
This module keeps arboreto's own GRNBoost2 implementation — the same
``infer_partial_network`` worker, ``SGBM_KWARGS`` regressor settings and
early-stopping monitor that ``arboreto.algo.grnboost2`` uses — and only
replaces the execution backend: joblib processes instead of a dask graph.

NOT verified against ``arboreto.algo.grnboost2`` output, because that entry
point cannot be executed in this sandbox at all (LocalCluster fails to bind).
The per-target computation is arboreto's own ``infer_partial_network`` called
with ``SGBM_KWARGS``, so results should match up to the ordering of concatenated
partial results; this remains an assumption, not a measured fact. Anyone running
outside the sandbox should confirm it before relying on exact reproduction.
"""
import numpy as np

# pySCENIC 0.12.1 predates numpy 1.24 and still references np.object et al.
for _n, _b in [("object", object), ("bool", bool), ("int", int),
               ("float", float), ("str", str), ("complex", complex)]:
    if not hasattr(np, _n):
        setattr(np, _n, _b)

import pandas as pd
from joblib import Parallel, delayed
from arboreto.core import (
    SGBM_KWARGS, EARLY_STOP_WINDOW_LENGTH, RF_KWARGS,
    infer_partial_network, to_tf_matrix, target_gene_indices,
)

__all__ = ["grnboost2_local"]


def grnboost2_local(expression_data, tf_names, gene_names=None, *,
                    n_jobs=-1, seed=666, limit=None, verbose=True,
                    early_stop_window_length=EARLY_STOP_WINDOW_LENGTH,
                    regressor_type="GBM", regressor_kwargs=None):
    """Infer a GRN with GRNBoost2. Returns DataFrame[TF, target, importance].

    Parameters mirror ``arboreto.algo.grnboost2`` except ``client_or_address``,
    which is replaced by ``n_jobs``.
    """
    if isinstance(expression_data, pd.DataFrame):
        gene_names = list(expression_data.columns)
        matrix = expression_data.to_numpy(dtype=np.float32, copy=False)
    else:
        if gene_names is None:
            raise ValueError("gene_names is required when passing a matrix")
        matrix = np.asarray(expression_data, dtype=np.float32)
        gene_names = list(gene_names)

    if regressor_kwargs is None:
        regressor_kwargs = SGBM_KWARGS if regressor_type.upper() == "GBM" else RF_KWARGS

    tf_matrix, tf_matrix_gene_names = to_tf_matrix(matrix, gene_names, tf_names)
    targets = list(target_gene_indices(gene_names, "all"))
    if verbose:
        print(f"[grnboost2_local] {len(targets)} targets x "
              f"{len(tf_matrix_gene_names)} TFs, {matrix.shape[0]} cells, n_jobs={n_jobs}",
              flush=True)

    def _one(i):
        return infer_partial_network(
            regressor_type, regressor_kwargs,
            tf_matrix, tf_matrix_gene_names,
            gene_names[i], matrix[:, i],
            False, early_stop_window_length, seed)

    parts = Parallel(n_jobs=n_jobs, backend="loky", verbose=5 if verbose else 0)(
        delayed(_one)(i) for i in targets)

    parts = [p for p in parts if p is not None and len(p)]
    if not parts:
        return pd.DataFrame(columns=["TF", "target", "importance"])
    links = pd.concat(parts, ignore_index=True, sort=False)
    links = links.sort_values("importance", ascending=False).reset_index(drop=True)
    return links.head(limit) if limit else links
