#!/usr/bin/env python
"""Stage 3 REFERENCE pipeline - TF and receptor programme discovery from scRNA-seq.

Frozen baseline for the Dec 7 2026 hackathon. Implements the pre-registered
design in STAGE3_PREREG.md: a SCENIC-based scRNA analogue of Chung et al. 2026
(Nature 651:1077) that reuses Chung's statistical scaffold verbatim.

This is a BASELINE, not a solution. Criterion C6 (TF -> receptor edges) is
deliberately minimal.

Usage
-----
python stage3_reference_pipeline.py \
    --h5ad  /path/to/data.h5ad \
    --label-map gse156728 \
    --outdir out_gse156728 --tag gse156728

Stages are cached in --outdir; re-running skips completed stages unless --force.
"""
from __future__ import annotations

# ---------------------------------------------------------------- numpy shim
# pySCENIC 0.12.1 (last PyPI release, 2022) predates numpy 1.24 and still
# references np.object / np.bool.  Restore the removed aliases BEFORE any
# pyscenic / ctxcore import.  (STAGE3_PREREG.md section 8 note 1.)
import numpy as _np

for _n, _b in [("object", object), ("bool", bool), ("int", int),
               ("float", float), ("str", str), ("complex", complex)]:
    if not hasattr(_np, _n):
        setattr(_np, _n, _b)

import argparse
import json
import os
import pickle
import sys
import time
import warnings
from collections import defaultdict

import numpy as np
import pandas as pd
import scipy.sparse as sp

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
# multiprocessing_on_dill shim (sdist-only on PyPI, unbuildable in-sandbox).
# Must be importable by child processes too -> put it on PYTHONPATH.
_SHIM = os.path.join(HERE, "scenic_shims")


def _write_mp_shim(root):
    """Create the `multiprocessing_on_dill` stand-in pySCENIC 0.12.1 needs.

    pyscenic.prune imports `multiprocessing_on_dill.connection.Pipe` and
    `.context.Process` for its `custom_multiprocessing` backend.  That package
    is sdist-only on PyPI and cannot be fetched or built in this sandbox, so
    the standard-library equivalents are re-exported bound to a *fork* context
    (the start method the upstream package assumes; macOS defaults to spawn).
    Declared as a deviation in METHODS.md.
    """
    pkg = os.path.join(root, "multiprocessing_on_dill")
    os.makedirs(pkg, exist_ok=True)
    files = {
        "__init__.py": ("import multiprocessing as _mp\n"
                        "from multiprocessing import *  # noqa: F401,F403\n"
                        "_CTX = _mp.get_context('fork')\n"),
        "connection.py": ("from multiprocessing.connection import *  # noqa: F401,F403\n"
                          "from multiprocessing.connection import Connection, wait  # noqa: F401\n"
                          "import multiprocessing as _mp\n"
                          "Pipe = _mp.get_context('fork').Pipe\n"),
        "context.py": ("import multiprocessing as _mp\n"
                       "from multiprocessing.context import *  # noqa: F401,F403\n"
                       "Process = _mp.get_context('fork').Process\n"),
    }
    for name, body in files.items():
        p = os.path.join(pkg, name)
        if not os.path.exists(p):
            with open(p, "w") as fh:
                fh.write(body)


_write_mp_shim(_SHIM)
for _p in (HERE, _SHIM):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
os.environ["PYTHONPATH"] = os.pathsep.join(
    [HERE, _SHIM] + ([os.environ["PYTHONPATH"]] if os.environ.get("PYTHONPATH") else []))

SEED = 0
GRNBOOST_SEED = 666  # arboreto default

# ------------------------------------------------------------------ constants

# Receptor panel, frozen in STAGE3_PREREG.md section 5.
RECEPTOR_PANEL = {
    "inhibitory": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "BTLA", "CD160",
                   "CD244", "VSIR"],
    "terminal_ectoenzyme": ["ENTPD1", "NT5E", "CD101", "CD38"],
    "costimulatory": ["TNFRSF9", "TNFRSF18", "TNFRSF4", "ICOS", "CD28"],
    "trafficking_residency": ["CXCR6", "CX3CR1", "CCR7", "SELL", "S1PR1",
                              "ITGAE", "ITGA1"],
    "cytokine": ["IL7R", "IL2RB", "IL21R", "IL10RA", "TGFBR2"],
}
RECEPTORS = [g for v in RECEPTOR_PANEL.values() for g in v]
RECEPTOR_CLASS = {g: k for k, v in RECEPTOR_PANEL.items() for g in v}

# Zheng 2021 (GSE156728) 17 CD8 meta-clusters -> Chung's 6 human categories.
# ISG and MAIT are dropped, as Chung did.
LABEL_MAPS = {
    "gse156728": {
        "CD8.c01.Tn.MAL": "naive",
        "CD8.c02.Tm.IL7R": "TM",
        "CD8.c03.Tm.RPS12": "TM",
        "CD8.c04.Tm.CD52": "TM",
        "CD8.c17.Tm.NME1": "TM",
        "CD8.c05.Tem.CXCR5": "TEM",
        "CD8.c06.Tem.GZMK": "TEM",
        "CD8.c07.Temra.CX3CR1": "TEM",
        "CD8.c08.Tk.TYROBP": "TK",
        "CD8.c09.Tk.KIR2DL4": "TK",
        "CD8.c10.Trm.ZNF683": "TRM",
        "CD8.c11.Tex.PDCD1": "TEX",
        "CD8.c12.Tex.CXCL13": "TEX",
        "CD8.c13.Tex.myl12a": "TEX",
        "CD8.c14.Tex.TCF7": "TEX",
        "CD8.c15.ISG.IFIT1": None,     # excluded (Chung excluded ISG)
        "CD8.c16.MAIT.SLC4A10": None,  # excluded (Chung excluded MAIT)
    },
    # Januszyk 2026 publishes only three CD8 fine labels.  They are NOT the
    # Chung state axis: there is no TRM and no TEX label, so the TEX-vs-TRM
    # contrast that C1 and C3 are defined on does not exist here.
    "januszyk": {
        "Lym T CD8+/GZMB+": "CD8_GZMB",
        "Lym T CD8+/GZMK+": "CD8_GZMK",
        "Lym T CD8+/ISG15+": "CD8_ISG15",
    },
}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


class Timer:
    def __init__(self, store, key):
        self.store, self.key = store, key

    def __enter__(self):
        self.t0 = time.time()
        return self

    def __exit__(self, *a):
        self.store[self.key] = round(time.time() - self.t0, 1)
        log(f"  {self.key}: {self.store[self.key]} s")


def stratified_subsample(obs, n_target, min_per_sample, seed=SEED,
                         by="pseudo_sample"):
    """Proportional subsample within each group of `by`.

    When `by` is "pseudo_sample" the per-group draw is floored at
    `min_per_sample` so no donor x state group is wiped out; that floor can
    push the total well above `n_target` when there are many groups, so the
    GRN subsample strafifies by state only and applies no floor.
    """
    rng = np.random.default_rng(seed)
    frac = n_target / len(obs)
    floor = min_per_sample if by == "pseudo_sample" else 0
    out = []
    for _, members in obs.groupby(by, observed=True).groups.items():
        members = np.asarray(members)
        k = min(len(members), max(floor, int(round(len(members) * frac))))
        if k:
            out.append(rng.choice(members, size=k, replace=False))
    return np.concatenate(out)


# ------------------------------------------------------------------- stage 1

def prepare(args, meta):
    """Load h5ad, map labels, select genes, return (expr DataFrame, obs)."""
    import anndata as ad

    log(f"reading {args.h5ad}")
    A = ad.read_h5ad(args.h5ad)
    meta["input_cells_total"], meta["input_genes_total"] = A.shape

    # optional split restriction (Januszyk carries a dev/validation column)
    if args.split_col and args.split_col in A.obs.columns:
        keep = A.obs[args.split_col].astype(str) == args.split_value
        A = A[keep.values].copy()
        meta["split_filter"] = f"{args.split_col}=={args.split_value}"
        meta["cells_after_split"] = int(A.n_obs)
        log(f"  split filter -> {A.n_obs} cells")

    # ---- state mapping
    lmap = LABEL_MAPS[args.label_map]
    raw = A.obs[args.label_col].astype(str)
    unknown = sorted(set(raw.unique()) - set(lmap))
    if unknown:
        raise SystemExit(f"labels not in map '{args.label_map}': {unknown}")
    state = raw.map(lmap)
    dropped = sorted({k for k, v in lmap.items() if v is None} & set(raw.unique()))
    meta["labels_excluded"] = dropped
    meta["cells_excluded_by_label"] = int(state.isna().sum())
    A = A[~state.isna().values].copy()
    A.obs["state"] = pd.Categorical(state.dropna().values)
    meta["states"] = sorted(A.obs["state"].unique().tolist())
    meta["cells_after_label_filter"] = int(A.n_obs)
    log(f"  states {meta['states']}  ({A.n_obs} cells)")

    # ---- donor / pseudo-sample
    A.obs["donor"] = A.obs[args.donor_col].astype(str)
    A.obs["pseudo_sample"] = A.obs["donor"].astype(str) + "|" + A.obs["state"].astype(str)
    grp = A.obs.groupby("pseudo_sample", observed=True).size()
    good = set(grp[grp >= args.min_cells_per_sample].index)
    meta["pseudo_samples_total"] = int(len(grp))
    meta["pseudo_samples_kept"] = int(len(good))
    meta["min_cells_per_sample"] = args.min_cells_per_sample
    A = A[A.obs["pseudo_sample"].isin(good).values].copy()
    meta["cells_after_sample_filter"] = int(A.n_obs)
    log(f"  pseudo-samples {len(good)}/{len(grp)} with >={args.min_cells_per_sample} cells"
        f"  -> {A.n_obs} cells")

    # ---- optional global subsample (declared deviation when used)
    if args.max_cells and A.n_obs > args.max_cells:
        idx = stratified_subsample(A.obs, args.max_cells, args.min_cells_per_sample)
        A = A[A.obs_names.isin(set(idx))].copy()
        meta["subsampled"] = True
        meta["cells_after_subsample"] = int(A.n_obs)
        log(f"  SUBSAMPLED to {A.n_obs} cells (target {args.max_cells})")
    else:
        meta["subsampled"] = False

    # ---- gene selection.  min_cells filter, then UNION the ground-truth TFs
    # and the frozen receptor panel back in (prereg section 8: ZSCAN20 was
    # silently removed by routine filtering in the smoke test).
    ref = pd.read_csv(args.chung_ref)
    chung_tfs = sorted(set(ref["tf_human"].dropna().astype(str)) - {"nan", ""})
    X = A.X if sp.issparse(A.X) else sp.csr_matrix(A.X)
    n_cells_per_gene = np.asarray((X > 0).sum(0)).ravel()
    thresh = max(3, int(round(args.min_cell_frac * A.n_obs)))
    passed = n_cells_per_gene >= thresh
    genes = pd.Index(A.var_names)
    base = set(genes[passed])

    present = set(genes)
    rescue_tf = sorted((set(chung_tfs) & present) - base)
    rescue_rc = sorted((set(RECEPTORS) & present) - base)
    keep = sorted(base | set(rescue_tf) | set(rescue_rc))

    meta["gene_min_cells_threshold"] = int(thresh)
    meta["genes_passing_min_cells"] = int(len(base))
    meta["genes_retained"] = int(len(keep))
    meta["chung_tfs_total"] = len(chung_tfs)
    meta["chung_tfs_absent_from_matrix"] = sorted(set(chung_tfs) - present)
    meta["chung_tfs_rescued_by_union"] = rescue_tf
    meta["chung_tfs_in_retained_set"] = int(len(set(chung_tfs) & set(keep)))
    meta["receptors_absent_from_matrix"] = sorted(set(RECEPTORS) - present)
    meta["receptors_rescued_by_union"] = rescue_rc
    log(f"  genes: {len(base)} pass min_cells>={thresh}; "
        f"+{len(rescue_tf)} Chung TFs and +{len(rescue_rc)} receptors rescued "
        f"-> {len(keep)}")
    log(f"  Chung TFs absent from matrix entirely: "
        f"{len(meta['chung_tfs_absent_from_matrix'])}")

    A = A[:, keep].copy()

    ex = pd.DataFrame(
        np.asarray(A.X.todense() if sp.issparse(A.X) else A.X, dtype=np.float32),
        index=A.obs_names, columns=A.var_names)
    obs = A.obs[["state", "donor", "pseudo_sample"] +
                [c for c in [args.cancer_col] if c and c in A.obs.columns]].copy()
    if args.cancer_col and args.cancer_col in A.obs.columns:
        obs["cancer"] = A.obs[args.cancer_col].astype(str)
    del A
    return ex, obs


# ------------------------------------------------------------------- stage 2

def run_grn(ex, args, meta):
    from grnboost_local import grnboost2_local

    tf_names = [t.strip() for t in open(args.tf_list) if t.strip()]
    tf_names = [t for t in tf_names if t in set(ex.columns)]
    meta["n_tfs_in_matrix"] = len(tf_names)
    log(f"GRNBoost2: {ex.shape[0]} cells x {ex.shape[1]} genes, {len(tf_names)} TFs")
    with Timer(meta["runtime_s"], "grnboost2"):
        adj = grnboost2_local(ex, tf_names=tf_names, n_jobs=args.n_jobs,
                              seed=GRNBOOST_SEED, verbose=True)
    meta["n_adjacencies"] = int(len(adj))
    return adj


def run_modules(adj, ex, meta):
    from pyscenic.utils import modules_from_adjacencies
    log("building co-expression modules")
    with Timer(meta["runtime_s"], "modules"):
        mods = list(modules_from_adjacencies(adj, ex))
    meta["n_modules"] = len(mods)
    log(f"  {len(mods)} modules")
    return mods


def run_prune(mods, args, meta):
    from ctxcore.rnkdb import FeatherRankingDatabase
    from pyscenic.prune import prune2df

    feathers = sorted(f for f in os.listdir(args.cistarget_dir)
                      if f.startswith("hg38") and f.endswith(".feather"))
    dbs = [FeatherRankingDatabase(fname=os.path.join(args.cistarget_dir, f),
                                  name=f.split(".")[0]) for f in feathers]
    meta["cistarget_dbs"] = [d.name for d in dbs]
    log(f"prune2df over {len(dbs)} rankings dbs, {len(mods)} modules")
    with Timer(meta["runtime_s"], "prune2df"):
        df = prune2df(dbs, mods, args.motif_annotations,
                      client_or_address="custom_multiprocessing",
                      num_workers=args.n_jobs)
    meta["n_pruned_rows"] = int(len(df))
    log(f"  {len(df)} enriched (TF, motif) rows")
    return df


def regulons_from_pruned(df, meta, min_targets=10):
    """Assemble regulons straight from the pruned enrichment table.

    STAGE3_PREREG.md section 8 note 4: df2regulons stalls, so union the
    TargetGenes per TF, take the max weight across motifs, drop self-edges and
    keep regulons with >= min_targets targets.  Declared deviation from stock
    pySCENIC.
    """
    from ctxcore.genesig import Regulon

    col = ("Enrichment", "TargetGenes")
    tg = df[col] if col in df.columns else df["TargetGenes"]
    per_tf = defaultdict(dict)
    for key, pairs in tg.items():
        tf = key[0] if isinstance(key, tuple) else key
        for gene, w in pairs:
            if gene == tf:
                continue
            prev = per_tf[tf].get(gene)
            if prev is None or w > prev:
                per_tf[tf][gene] = float(w)
    regs = [Regulon(name=f"{tf}(+)", gene2weight=g2w, transcription_factor=tf,
                    gene2occurrence={})
            for tf, g2w in per_tf.items() if len(g2w) >= min_targets]
    meta["regulon_min_targets"] = min_targets
    meta["n_regulons"] = len(regs)
    meta["regulon_target_sizes"] = {
        "min": int(min(len(r.gene2weight) for r in regs)) if regs else 0,
        "median": int(np.median([len(r.gene2weight) for r in regs])) if regs else 0,
        "max": int(max(len(r.gene2weight) for r in regs)) if regs else 0}
    log(f"  {len(regs)} regulons with >={min_targets} targets")
    return regs


def run_aucell(ex, regs, args, meta, chunk=20000):
    from pyscenic.aucell import aucell
    log(f"AUCell: {len(regs)} regulons x {ex.shape[0]} cells")
    outs = []
    with Timer(meta["runtime_s"], "aucell"):
        for i in range(0, ex.shape[0], chunk):
            outs.append(aucell(ex.iloc[i:i + chunk], regs,
                               num_workers=args.n_jobs, seed=SEED))
            log(f"  aucell chunk {i}-{min(i + chunk, ex.shape[0])}")
    auc = pd.concat(outs)
    auc.columns = [c.replace("(+)", "") for c in auc.columns]
    return auc


# ------------------------------------------------------------------- stage 3
# Chung Methods, "Identification of single-state and multi-state TF genes",
# applied verbatim to the TF x pseudo-sample activity matrix.

def build_activity(auc, obs, meta):
    """TF x pseudo-sample mean AUCell, plus the sample -> state/donor map."""
    df = auc.copy()
    df["pseudo_sample"] = obs.loc[df.index, "pseudo_sample"].values
    A = df.groupby("pseudo_sample").mean().T          # TF x sample
    smeta = (obs.drop_duplicates("pseudo_sample")
                .set_index("pseudo_sample")
                .loc[A.columns, [c for c in ["state", "donor", "cancer"]
                                 if c in obs.columns]])
    meta["activity_shape"] = list(A.shape)
    meta["n_zero_entries_activity"] = int((A.values == 0).sum())
    return A, smeta


def log_activity(A, meta=None):
    pos = A.values[A.values > 0]
    eps = float(pos.min() / 2) if pos.size else 1e-9
    if meta is not None:
        meta["log_pseudocount_eps"] = eps
    return np.log2(A + eps)


def universal_tfs(A, top_frac=0.10, cv_cut=0.5):
    """Chung: mean activity in the top 10% AND coefficient of variation < 0.5."""
    mean = A.mean(axis=1)
    sd = A.std(axis=1, ddof=1)
    cv = sd / mean.replace(0, np.nan)
    cut = mean.quantile(1 - top_frac)
    return sorted(A.index[(mean >= cut) & (cv < cv_cut)])


def _ttest(Alog, mask_t, mask_b):
    from scipy import stats
    t, p = stats.ttest_ind(Alog.values[:, mask_t], Alog.values[:, mask_b],
                           axis=1, equal_var=True)
    lfc = (Alog.values[:, mask_t].mean(1) - Alog.values[:, mask_b].mean(1))
    return pd.DataFrame({"t": t, "p": p, "log2fc": lfc}, index=Alog.index)


def round1_calls(Alog, states_vec, universal, p_cut=0.05, lfc_cut=0.5):
    """Target-vs-background unpaired t-test per state."""
    out = {}
    tested = [tf for tf in Alog.index if tf not in set(universal)]
    sub = Alog.loc[tested]
    for st in sorted(set(states_vec)):
        mt = np.asarray(states_vec) == st
        mb = ~mt
        if mt.sum() < 2 or mb.sum() < 2:
            continue
        r = _ttest(sub, mt, mb)
        r["called"] = (r["p"] < p_cut) & (r["log2fc"] > lfc_cut)
        out[st] = r
    return out


def round2_calls(Alog, states_vec, active, a="TEX", b="TRM",
                 p_cut=0.05, lfc_cut=0.5):
    """Second round: unpaired t-test between the two focal states only."""
    sv = np.asarray(states_vec)
    ma, mb = sv == a, sv == b
    if ma.sum() < 2 or mb.sum() < 2:
        return None
    sub = Alog.loc[sorted(active)] if active else Alog
    r = _ttest(sub, ma, mb)
    cls = np.where((r["p"] < p_cut) & (r["log2fc"] > lfc_cut), f"{a}_single",
          np.where((r["p"] < p_cut) & (r["log2fc"] < -lfc_cut), f"{b}_single",
                   "multi"))
    r["call"] = cls
    return r


def full_stats(Alog, states_vec, universal, focal=("TEX", "TRM"),
               p_cut=0.05, lfc_cut=0.5):
    """Round 1 (state vs background) then round 2 (the two focal states).

    Round 2 is run over every non-universal TF rather than only over round-1
    calls.  Chung's Fig 1f reports 34 TEXterm single-taskers while Fig 1d
    reports only 12 TEXterm-exclusive single-state TFs, so the second round
    cannot have been nested inside the first.  Declared in METHODS.md.
    """
    r1 = round1_calls(Alog, states_vec, universal, p_cut, lfc_cut)
    called = {st: set(df.index[df["called"]]) for st, df in r1.items()}
    a, b = focal
    pool = sorted(set(Alog.index) - set(universal))
    r2 = round2_calls(Alog, states_vec, pool, a, b, p_cut, lfc_cut) if pool else None
    return r1, called, r2


# ------------------------------------------------------------------- stage 4

def npn_shrinkage(X):
    """R huge::huge.npn default (npn.func='shrinkage') nonparanormal transform."""
    from scipy import stats
    n = X.shape[0]
    R = np.apply_along_axis(stats.rankdata, 0, X)
    Z = stats.norm.ppf(R / (n + 1.0))
    s = Z[:, 0].std(ddof=1)
    return Z / s if s > 0 else Z


def tf_tf_network(regs, adjacency_path, meta, target_density=0.15, seed=SEED):
    """Chung's TF-TF association recipe, on the GRNBoost2 edge-weight matrix.

    Chung averaged Taiji edge weights per TF-regulatee pair across samples and
    dropped regulatees with sd <= 1.  Taiji's W is dense and its weights are on
    a PageRank-propagated scale; GRNBoost2 importances are per-target feature
    importances in [0, 1], so the literal sd <= 1 cut removes every regulatee.
    The count under the literal rule is reported, and the filter is applied in
    its rank-equivalent form (drop regulatees at or below the median across-TF
    sd).  Declared in METHODS.md.
    """
    from scipy import stats

    adj = pd.read_parquet(adjacency_path)
    reg_tfs = sorted({r.transcription_factor for r in regs})
    adj = adj[adj["TF"].isin(reg_tfs)]
    W = (adj.pivot_table(index="TF", columns="target", values="importance",
                         aggfunc="mean").fillna(0.0))
    meta["network_W_shape_raw"] = list(W.shape)
    meta["network_W_nonzero_fraction"] = float((W.values > 0).mean())

    sd = W.std(axis=0, ddof=1)
    meta["network_regulatees_kept_literal_sd_gt_1"] = int((sd > 1.0).sum())
    cut = float(sd.median())
    keep = sd[sd > cut].index
    meta["network_regulatee_sd_cutoff_used"] = cut
    meta["network_regulatees_kept"] = int(len(keep))
    if len(keep) < 50 or W.shape[0] < 10:
        meta["network_status"] = "ABORTED: too few regulatees or TFs"
        return None, None, None
    Wk = W[keep]

    def corr_matrix(M):
        X = npn_shrinkage(M)
        C = np.nan_to_num(np.atleast_2d(stats.spearmanr(X).statistic), nan=0.0)
        np.fill_diagonal(C, 1.0)
        ev, V = np.linalg.eigh(C)
        if ev.min() < 1e-4:
            C = V @ np.diag(np.clip(ev, 1e-4, None)) @ V.T
            d = np.sqrt(np.diag(C))
            C = C / np.outer(d, d)
            return C, True
        return C, False

    C, proj = corr_matrix(Wk.values.T)          # regulatees x TFs
    meta["network_psd_projection"] = proj
    tfs = list(Wk.index)
    iu = np.triu_indices(len(tfs), 1)
    meta["network_n_tf_pairs"] = int(len(iu[0]))

    prec, alpha, dens, grid = _glasso_to_density(C, target_density)
    if prec is None:
        meta["network_status"] = "ABORTED: graphical lasso did not converge"
        return None, None, None
    meta["network_glasso_alpha"] = alpha
    meta["network_density"] = dens
    meta["network_target_density"] = target_density

    pc = -prec / np.sqrt(np.outer(np.diag(prec), np.diag(prec)))
    np.fill_diagonal(pc, 0.0)
    edges = pd.DataFrame({"tf1": [tfs[i] for i in iu[0]],
                          "tf2": [tfs[j] for j in iu[1]],
                          "partial_cor": pc[iu], "spearman": C[iu]})
    edges = edges[edges["partial_cor"].abs() > 1e-8].reset_index(drop=True)
    meta["network_n_edges"] = int(len(edges))
    meta["network_status"] = "ok"

    # ---- Chung's control: shuffle the TF-regulatee edge weights
    from sklearn.covariance import graphical_lasso
    rng = np.random.default_rng(seed)
    flat = Wk.values.ravel().copy()
    rng.shuffle(flat)
    Cn, _ = corr_matrix(flat.reshape(Wk.shape).T)
    null_by_alpha = {}
    for a in grid:
        try:
            _, pn = graphical_lasso(Cn, alpha=a, max_iter=300)
            null_by_alpha[a] = int((np.abs(pn[iu]) > 1e-8).sum())
        except Exception:
            null_by_alpha[a] = None
    meta["network_null_n_edges"] = null_by_alpha.get(alpha)
    if meta["network_null_n_edges"] is not None and len(edges):
        meta["network_null_edge_fraction"] = round(
            meta["network_null_n_edges"] / len(edges), 4)
    zero = [a for a, n in null_by_alpha.items() if n == 0]
    meta["network_alpha_with_zero_null_edges"] = min(zero) if zero else None
    meta["network_null_edges_by_alpha"] = {str(k): v for k, v in
                                           sorted(null_by_alpha.items())}
    return edges, tfs, C


ALPHA_GRID = (0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1, 0.08, 0.06, 0.05, 0.04,
              0.035, 0.03, 0.025, 0.02, 0.015, 0.01, 0.005)


def _glasso_to_density(C, target, alphas=ALPHA_GRID):
    from sklearn.covariance import graphical_lasso
    iu = np.triu_indices(C.shape[0], 1)
    best = (None, None, None, 1e9)
    ok = []
    for a in alphas:
        try:
            _, prec = graphical_lasso(C, alpha=a, max_iter=300)
        except Exception:
            continue
        ok.append(a)
        d = float((np.abs(prec[iu]) > 1e-8).sum() / len(iu[0]))
        if abs(d - target) < best[3]:
            best = (prec, a, d, abs(d - target))
    return best[0], best[1], best[2], ok


def leiden_communities(edges, tfs, meta, resolution=0.9, seed=SEED):
    import igraph as ig
    import leidenalg as la
    g = ig.Graph()
    g.add_vertices(tfs)
    g.add_edges(list(zip(edges["tf1"], edges["tf2"])))
    g.es["weight"] = np.abs(edges["partial_cor"].values)
    part = la.find_partition(g, la.RBConfigurationVertexPartition,
                             weights="weight", resolution_parameter=resolution,
                             seed=seed, n_iterations=-1)
    meta["leiden_resolution"] = resolution
    meta["leiden_modularity"] = float(part.modularity)
    comm = pd.DataFrame({"tf": tfs, "community": part.membership})
    comm = comm[comm["tf"].isin(set(edges["tf1"]) | set(edges["tf2"]))]
    meta["leiden_n_communities"] = int(comm["community"].nunique())
    meta["leiden_community_sizes"] = (comm["community"].value_counts()
                                      .sort_index().to_dict())
    return comm


def enrich_communities(comm, meta, min_size=5):
    import gseapy
    libs = ["GO_Biological_Process_2023", "KEGG_2021_Human",
            "MSigDB_Hallmark_2020", "MSigDB_Oncogenic_Signatures"]
    rows = []
    for c, sub in comm.groupby("community"):
        genes = sorted(sub["tf"])
        if len(genes) < min_size:
            continue
        try:
            e = gseapy.enrichr(gene_list=genes, gene_sets=libs,
                               organism="human", outdir=None).results
        except Exception as ex:
            meta.setdefault("enrichment_errors", []).append(
                f"community {c}: {type(ex).__name__}: {ex}")
            continue
        e = e[e["Adjusted P-value"] < 0.05].copy()
        e.insert(0, "community", c)
        rows.append(e)
    if not rows:
        meta["enrichment_status"] = "no significant terms (or Enrichr unreachable)"
        return pd.DataFrame()
    out = pd.concat(rows, ignore_index=True)
    meta["enrichment_status"] = "ok"
    meta["enrichment_n_terms_fdr05"] = int(len(out))
    return out


# ------------------------------------------------------------------- stage 5

def receptor_pseudobulk(ex, obs, meta):
    """log2(CPM+1) of the frozen receptor panel, per pseudo-sample."""
    ps = obs.loc[ex.index, "pseudo_sample"].values
    present = [r for r in RECEPTORS if r in ex.columns]
    meta["receptors_in_matrix"] = present
    summed = ex.groupby(ps).sum()
    tot = summed.sum(axis=1)
    return np.log2(summed[present].div(tot, axis=0) * 1e6 + 1.0)


def tf_receptor_edges(regs, act, rexp, meta):
    """MINIMAL signed TF -> receptor layer (criterion C6 baseline)."""
    from scipy import stats
    present = list(rexp.columns)
    rexp = rexp.loc[act.index]

    rows = []
    for r in regs:
        tf = r.transcription_factor
        if tf not in act.columns:
            continue
        for g, w in r.gene2weight.items():
            if g not in present:
                continue
            rho, p = stats.spearmanr(act[tf].values, rexp[g].values)
            rows.append({"tf": tf, "receptor": g,
                         "receptor_class": RECEPTOR_CLASS[g],
                         "grn_weight": float(w), "spearman_rho": float(rho),
                         "spearman_p": float(p),
                         "sign": "+" if rho > 0 else "-",
                         "n_pseudo_samples": int(len(act))})
    out = pd.DataFrame(rows)
    meta["n_tf_receptor_edges"] = int(len(out))
    if len(out):
        meta["n_tf_receptor_edges_p05"] = int((out["spearman_p"] < 0.05).sum())
        meta["n_tfs_with_receptor_edge"] = int(out["tf"].nunique())
    return out


# ------------------------------------------------------------------- stage 6
# Pre-registered criteria C1-C5.

def _recall(called_set, truth):
    return len(set(called_set) & set(truth)) / len(truth)


def score_c1(r2, truth34, focal_a="TEX", n_boot=2000, seed=SEED):
    if r2 is None:
        return {"status": "NOT ASSESSABLE", "recall": None}
    called = set(r2.index[r2["call"] == f"{focal_a}_single"])
    hit = np.array([t in called for t in truth34])
    rng = np.random.default_rng(seed)
    bs = [hit[rng.integers(0, len(hit), len(hit))].mean() for _ in range(n_boot)]
    return {"status": "ok",
            "n_truth": len(truth34),
            "n_recovered": int(hit.sum()),
            "recall": float(hit.mean()),
            "ci95": [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            "recovered": sorted(np.array(truth34)[hit].tolist()),
            "missed": sorted(np.array(truth34)[~hit].tolist()),
            "n_called_total": len(called),
            "bootstrap_n": n_boot}


def score_c2(Alog, states_vec, universal, truth34, focal, real_recall,
             n_perm=100, seed=SEED):
    rng = np.random.default_rng(seed)
    sv = np.asarray(states_vec)
    vals = []
    for _ in range(n_perm):
        perm = rng.permutation(sv)
        _, _, r2 = full_stats(Alog, perm, universal, focal)
        if r2 is None:
            vals.append(0.0)
            continue
        called = set(r2.index[r2["call"] == f"{focal[0]}_single"])
        vals.append(_recall(called, truth34))
    vals = np.array(vals)
    return {"n_permutations": n_perm,
            "null_recall_mean": float(vals.mean()),
            "null_recall_sd": float(vals.std(ddof=1)),
            "null_recall_max": float(vals.max()),
            "null_recall_q95": float(np.percentile(vals, 95)),
            "real_recall": real_recall,
            "empirical_p": float((np.sum(vals >= real_recall) + 1) / (n_perm + 1))}


def score_c3(Alog, states_vec, focal, tex34, trm20):
    from sklearn.metrics import roc_auc_score
    r2all = round2_calls(Alog, states_vec, active=None, a=focal[0], b=focal[1])
    if r2all is None:
        return {"status": "NOT ASSESSABLE", "auroc": None}, None
    s = r2all["t"]
    cov_t = [g for g in tex34 if g in s.index]
    cov_r = [g for g in trm20 if g in s.index]
    res = {"status": "ok",
           "n_texterm_covered": len(cov_t), "n_trm_covered": len(cov_r),
           "n_texterm_total": len(tex34), "n_trm_total": len(trm20)}
    if len(cov_t) >= 3 and len(cov_r) >= 3:
        y = [1] * len(cov_t) + [0] * len(cov_r)
        res["auroc_covered"] = float(roc_auc_score(y, list(s[cov_t]) + list(s[cov_r])))
    else:
        res["auroc_covered"] = None
    sc = {g: float(s[g]) if g in s.index else 0.0 for g in list(tex34) + list(trm20)}
    y = [1] * len(tex34) + [0] * len(trm20)
    res["auroc_fixed_denominator"] = float(
        roc_auc_score(y, [sc[g] for g in list(tex34) + list(trm20)]))
    res["auroc"] = res["auroc_fixed_denominator"]
    res["note"] = ("auroc_fixed_denominator keeps the pre-registered 34/20 "
                   "denominators by giving TFs without a regulon the neutral "
                   "score 0; auroc_covered uses only TFs the method scored.")
    return res, r2all


def score_c4(Alog, smeta, universal, focal, real_calls, meta):
    if "cancer" not in smeta.columns:
        return {"status": "NOT ASSESSED: no tumour-type column"}
    types = sorted(smeta["cancer"].unique())
    if len(types) < 3 or not real_calls:
        return {"status": "NOT ASSESSED: <3 tumour types or no calls"}
    majority = len(types) // 2 + 1
    counts = defaultdict(int)
    per_fold = {}
    for ct in types:
        keep = (smeta["cancer"] != ct).values
        sub = Alog.loc[:, keep]
        svv = smeta["state"].values[keep]
        vc = pd.Series(svv).value_counts()
        if len(vc) < 2 or vc.min() < 2 or not all(f in set(svv) for f in focal):
            per_fold[ct] = "skipped"
            continue
        _, _, r2 = full_stats(sub, svv, universal, focal)
        c = set(r2.index[r2["call"] == f"{focal[0]}_single"]) if r2 is not None else set()
        per_fold[ct] = len(c)
        for tf in c:
            counts[tf] += 1
    n_ok = sum(1 for v in per_fold.values() if v != "skipped")
    rep = [tf for tf in real_calls if counts[tf] >= majority]
    return {"status": "ok", "tumour_types": types, "n_folds": n_ok,
            "majority_threshold": majority,
            "n_real_calls": len(real_calls),
            "n_replicating": len(rep),
            "fraction_replicating": len(rep) / len(real_calls),
            "calls_per_fold": per_fold,
            "replicating": sorted(rep)}


def score_c5(Alog, smeta, universal, focal, real_calls, n_boot=100,
             survive_frac=0.8, seed=SEED):
    if not real_calls:
        return {"status": "NOT ASSESSED: no calls"}
    rng = np.random.default_rng(seed)
    donors = sorted(smeta["donor"].unique())
    by_donor = {d: np.where(smeta["donor"].values == d)[0] for d in donors}
    counts = defaultdict(int)
    n_ok = 0
    for _ in range(n_boot):
        pick = rng.choice(donors, size=len(donors), replace=True)
        idx = np.concatenate([by_donor[d] for d in pick])
        svv = smeta["state"].values[idx]
        vc = pd.Series(svv).value_counts()
        if len(vc) < 2 or vc.min() < 2 or not all(f in set(svv) for f in focal):
            continue
        _, _, r2 = full_stats(Alog.iloc[:, idx], svv, universal, focal)
        if r2 is None:
            continue
        n_ok += 1
        for tf in set(r2.index[r2["call"] == f"{focal[0]}_single"]):
            counts[tf] += 1
    if n_ok == 0:
        return {"status": "NOT ASSESSED: no usable bootstrap replicate"}
    surv = {tf: counts[tf] / n_ok for tf in real_calls}
    keep = [tf for tf, f in surv.items() if f >= survive_frac]
    return {"status": "ok", "n_bootstraps": n_boot, "n_usable": n_ok,
            "n_donors": len(donors), "survival_threshold": survive_frac,
            "n_real_calls": len(real_calls), "n_surviving": len(keep),
            "fraction_surviving": len(keep) / len(real_calls),
            "survival": {k: round(v, 3) for k, v in sorted(surv.items())}}


# ------------------------------------------------------------------------ main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--label-col", default="meta.cluster")
    ap.add_argument("--label-map", default="gse156728", choices=sorted(LABEL_MAPS))
    ap.add_argument("--donor-col", default="donor_id")
    ap.add_argument("--cancer-col", default="cancer_type")
    ap.add_argument("--split-col", default=None)
    ap.add_argument("--split-value", default="development")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--max-cells", type=int, default=0,
                    help="global cell cap applied before everything else")
    ap.add_argument("--grn-max-cells", type=int, default=0,
                    help="cap on cells used for GRNBoost2 / module building only; "
                         "AUCell and all statistics still use every retained cell")
    ap.add_argument("--min-cell-frac", type=float, default=0.01)
    ap.add_argument("--min-cells-per-sample", type=int, default=20)
    ap.add_argument("--n-jobs", type=int, default=max(1, (os.cpu_count() or 4) - 2))
    ap.add_argument("--n-perm", type=int, default=100)
    ap.add_argument("--focal", default="TEX,TRM",
                    help="two states for the second-round test; 'none' to skip")
    ap.add_argument("--data-root",
                    default="/Users/trentoncampos/Documents/tcell-exhaustion-data")
    ap.add_argument("--chung-ref", default=None)
    ap.add_argument("--cistarget-dir", default=None)
    ap.add_argument("--motif-annotations", default=None)
    ap.add_argument("--tf-list", default=None)
    ap.add_argument("--skip-network", action="store_true")
    ap.add_argument("--skip-enrichment", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)

    args.chung_ref = args.chung_ref or os.path.join(args.data_root, "reference",
                                                    "chung_tf_reference.csv")
    args.cistarget_dir = args.cistarget_dir or os.path.join(args.data_root, "cistarget")
    args.motif_annotations = args.motif_annotations or os.path.join(
        args.cistarget_dir, "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")
    args.tf_list = args.tf_list or os.path.join(args.cistarget_dir, "allTFs_hg38.txt")

    os.makedirs(args.outdir, exist_ok=True)
    np.random.seed(SEED)
    meta = {"tag": args.tag, "runtime_s": {},
            "seeds": {"numpy": SEED, "grnboost2": GRNBOOST_SEED,
                      "leiden": SEED, "bootstrap": SEED},
            "params": {k: v for k, v in vars(args).items()},
            "started": time.strftime("%Y-%m-%d %H:%M:%S")}
    t_all = time.time()

    def P(n):
        return os.path.join(args.outdir, f"{args.tag}_{n}")

    # ---------------- stages 1-2: expression -> regulons -> AUCell
    if args.force or not os.path.exists(P("auc.parquet")):
        with Timer(meta["runtime_s"], "prepare"):
            ex, obs = prepare(args, meta)
        obs.to_parquet(P("obs.parquet"))
        rexp = receptor_pseudobulk(ex, obs, meta)
        rexp.to_parquet(P("receptor_pseudobulk.parquet"))

        if args.grn_max_cells and ex.shape[0] > args.grn_max_cells:
            gi = stratified_subsample(obs, args.grn_max_cells,
                                      args.min_cells_per_sample, by="state")
            ex_grn = ex.loc[sorted(set(gi))]
            meta["grn_subsampled"] = True
            log(f"  GRN inference on a {ex_grn.shape[0]}-cell stratified subsample "
                f"(AUCell still scores all {ex.shape[0]} cells)")
        else:
            ex_grn = ex
            meta["grn_subsampled"] = False
        meta["grn_cells"] = int(ex_grn.shape[0])
        meta["aucell_cells"] = int(ex.shape[0])

        if args.force or not os.path.exists(P("adjacencies.parquet")):
            adj = run_grn(ex_grn, args, meta)
            adj.to_parquet(P("adjacencies.parquet"))
        else:
            adj = pd.read_parquet(P("adjacencies.parquet"))
            log(f"loaded cached adjacencies ({len(adj)})")
        mods = run_modules(adj, ex_grn, meta)
        del adj
        if args.force or not os.path.exists(P("pruned.pkl")):
            pruned = run_prune(mods, args, meta)
            with open(P("pruned.pkl"), "wb") as fh:
                pickle.dump(pruned, fh)   # parquet cannot hold the frozenset Context
        else:
            with open(P("pruned.pkl"), "rb") as fh:
                pruned = pickle.load(fh)
            log(f"loaded cached pruned table ({len(pruned)})")
        regs = regulons_from_pruned(pruned, meta)
        with open(P("regulons.pkl"), "wb") as fh:
            pickle.dump(regs, fh)
        del ex_grn
        auc = run_aucell(ex, regs, args, meta)
        auc.to_parquet(P("auc.parquet"))
        del ex
        json.dump(meta, open(P("meta_prep.json"), "w"), indent=2, default=str)
    else:
        log("loading cached AUCell / obs / regulons")
        auc = pd.read_parquet(P("auc.parquet"))
        obs = pd.read_parquet(P("obs.parquet"))
        rexp = pd.read_parquet(P("receptor_pseudobulk.parquet"))
        with open(P("regulons.pkl"), "rb") as fh:
            regs = pickle.load(fh)
        if os.path.exists(P("meta_prep.json")):
            cached = json.load(open(P("meta_prep.json")))
            cached.update({k: v for k, v in meta.items() if k in ("params", "started")})
            cached["runtime_s"] = {**cached.get("runtime_s", {}), **meta["runtime_s"]}
            meta = cached
        meta["n_regulons"] = len(regs)
        meta["reused_cached_scenic_output"] = True

    # ---------------- stage 3: activity matrix + Chung statistics
    A, smeta = build_activity(auc, obs, meta)
    A.to_csv(P("tf_sample_activity.csv"))
    A.T.groupby(smeta["state"].values).mean().T.to_csv(P("tf_state_activity.csv"))

    Alog = log_activity(A, meta)
    universal = universal_tfs(A)
    meta["n_universal_tfs"] = len(universal)
    meta["universal_tfs"] = universal

    sv = smeta["state"].values
    meta["samples_per_state"] = pd.Series(sv).value_counts().to_dict()
    focal = tuple(args.focal.split(",")) if args.focal.lower() != "none" else None
    if focal and not all(f in set(sv) for f in focal):
        meta["focal_status"] = (f"NOT ASSESSABLE: focal states {list(focal)} absent "
                                f"from the label set {sorted(set(sv))}")
        focal = None
    else:
        meta["focal_status"] = "ok" if focal else "skipped by request"

    r1, called, r2 = full_stats(Alog, sv, universal, focal or ("", ""))

    rows = []
    for st, df in r1.items():
        d = df.copy()
        d.insert(0, "state", st)
        d.insert(0, "tf", d.index)
        rows.append(d)
    calls = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    n_called = (calls[calls["called"]].groupby("tf").size()
                if len(calls) else pd.Series(dtype=int))
    calls["n_states_called"] = calls["tf"].map(lambda t: int(n_called.get(t, 0)))
    calls["tf_class"] = calls["n_states_called"].map(
        lambda n: "single_state" if n == 1 else ("multi_state" if n > 1 else "not_called"))
    calls["universal"] = calls["tf"].isin(universal)
    if r2 is not None:
        calls["round2_call"] = calls["tf"].map(r2["call"].to_dict())
        calls["round2_t"] = calls["tf"].map(r2["t"].to_dict())
        calls["round2_p"] = calls["tf"].map(r2["p"].to_dict())
        calls["round2_log2fc"] = calls["tf"].map(r2["log2fc"].to_dict())
    calls.to_csv(P("tf_calls.csv"), index=False)
    uniq = calls.drop_duplicates("tf") if len(calls) else calls
    meta["n_single_state_tfs"] = int((uniq["tf_class"] == "single_state").sum()) if len(uniq) else 0
    meta["n_multi_state_tfs"] = int((uniq["tf_class"] == "multi_state").sum()) if len(uniq) else 0
    meta["n_called_per_state"] = {st: int(df["called"].sum()) for st, df in r1.items()}
    if r2 is not None:
        meta["round2_counts"] = r2["call"].value_counts().to_dict()

    # ---------------- stage 4: TF-TF network
    edges = None
    if not args.skip_network:
        with Timer(meta["runtime_s"], "tf_tf_network"):
            edges, tfs, C = tf_tf_network(regs, P("adjacencies.parquet"), meta)
        if edges is not None and len(edges):
            edges.to_csv(P("tf_tf_edges.csv"), index=False)
            comm = leiden_communities(edges, tfs, meta)
            comm.to_csv(P("tf_communities.csv"), index=False)
            if not args.skip_enrichment:
                with Timer(meta["runtime_s"], "enrichment"):
                    enr = enrich_communities(comm, meta)
                if len(enr):
                    enr.to_csv(P("tf_community_enrichment.csv"), index=False)

    # ---------------- stage 5: TF -> receptor (minimal, criterion C6)
    act = auc.groupby(obs.loc[auc.index, "pseudo_sample"].values).mean()
    rec = tf_receptor_edges(regs, act, rexp, meta)
    if len(rec):
        rec.to_csv(P("tf_receptor_edges.csv"), index=False)

    # ---------------- stage 6: criteria
    ref = pd.read_csv(args.chung_ref)
    tex34 = sorted(ref.loc[ref["texterm_singletasker"], "tf_human"].dropna())
    trm20 = sorted(ref.loc[ref["trm_singletasker"], "tf_human"].dropna())
    have = set(A.index)
    uni = set(universal)
    meta["ground_truth"] = {
        "n_texterm_singletaskers": len(tex34),
        "n_trm_singletaskers": len(trm20),
        "texterm_with_a_regulon": sorted(set(tex34) & have),
        "n_texterm_with_a_regulon": len(set(tex34) & have),
        "texterm_flagged_universal": sorted(set(tex34) & uni),
        "trm_flagged_universal": sorted(set(trm20) & uni),
        "c1_ceiling_given_regulon_coverage":
            len((set(tex34) & have) - uni) / len(tex34),
        "ceiling_note": ("ZSCAN20 has no known binding motif, so any "
                         "motif-dependent method tops out at 33/34 even with "
                         "perfect coverage (STAGE3_PREREG.md section 7).")}
    crit = {}
    if focal is None:
        reason = meta.get("focal_status", "focal states unavailable")
        for c in ("C1", "C2", "C3", "C4", "C5"):
            crit[c] = {"status": "NOT ASSESSABLE", "reason": reason}
    else:
        with Timer(meta["runtime_s"], "C1"):
            crit["C1"] = score_c1(r2, tex34, focal[0])
        with Timer(meta["runtime_s"], "C2"):
            crit["C2"] = score_c2(Alog, sv, universal, tex34, focal,
                                  crit["C1"]["recall"], n_perm=args.n_perm)
        lo, hi = crit["C1"]["ci95"]
        c2 = crit["C2"]
        inside = lo <= c2["null_recall_mean"] <= hi
        c2["verdict_literal_prereg"] = (
            "C1 SCORES ZERO" if inside else "PASS")
        c2["verdict_permutation_test"] = (
            "PASS" if (c2["empirical_p"] < 0.05
                       and c2["real_recall"] > c2["null_recall_q95"]) else "FAIL")
        c2["verdict"] = (f"literal pre-registered rule: "
                         f"{c2['verdict_literal_prereg']}; "
                         f"permutation test: {c2['verdict_permutation_test']}")
        c2["verdict_note"] = (
            "STAGE3_PREREG.md section 5 zeroes C1 when the null recall falls "
            "inside the C1 bootstrap CI. When real recall is low the CI's "
            "lower bound is 0, so any null satisfies that condition "
            "mechanically. Both readings are reported: the literal rule, and "
            "a one-sided permutation test of real recall against the null "
            "distribution. They can disagree, and here they do.")
        with Timer(meta["runtime_s"], "C3"):
            crit["C3"], r2all = score_c3(Alog, sv, focal, tex34, trm20)
        if r2all is not None:
            r2all.reset_index(names="tf").to_csv(P("round2_all_tfs.csv"), index=False)
        real_calls = sorted(r2.index[r2["call"] == f"{focal[0]}_single"]) \
            if r2 is not None else []
        with Timer(meta["runtime_s"], "C4"):
            crit["C4"] = score_c4(Alog, smeta, universal, focal, real_calls, meta)
        with Timer(meta["runtime_s"], "C5"):
            crit["C5"] = score_c5(Alog, smeta, universal, focal, real_calls)
        known = set(ref["tf_human"].dropna())
        surv = crit["C5"].get("survival", {})
        repl = set(crit["C4"].get("replicating", []))
        short = [{"tf": tf,
                  "round2_log2fc": float(r2.loc[tf, "log2fc"]),
                  "round2_p": float(r2.loc[tf, "p"]),
                  "donor_survival": surv.get(tf),
                  "cross_cancer_replicates": tf in repl,
                  "in_chung_reference": tf in known}
                 for tf in real_calls]
        short.sort(key=lambda d: (-(d["donor_survival"] or 0), d["round2_p"]))
        crit["C7_shortlist"] = short[:25]
        crit["C7_novel_shortlist"] = [d for d in short
                                      if not d["in_chung_reference"]][:19]
    crit["C6"] = {"status": "MINIMAL BASELINE",
                  "n_edges": meta.get("n_tf_receptor_edges", 0),
                  "note": "regulon membership plus the sign of the pseudo-sample "
                          "Spearman correlation only; no CollecTRI precision control, "
                          "no state-conditional edges, no repressor model. "
                          "Left open for hackathon agents."}
    meta["criteria"] = crit
    meta["runtime_s"]["total"] = round(time.time() - t_all, 1)
    meta["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    json.dump(meta, open(P("results.json"), "w"), indent=2, default=str)
    log(f"done in {meta['runtime_s']['total']} s -> {P('results.json')}")
    return meta


if __name__ == "__main__":
    main()
