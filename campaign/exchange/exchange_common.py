"""Shared pieces of the split-versus-continuum worker/supervisor exchange.

Two workers annotate the SAME population with different models. For a supervisor to locate
where they disagree *per cell* -- not merely to notice that their summaries differ -- the two
submissions have to be comparable at the cell level. That is what this module fixes.

The assignment contract
-----------------------
Every annotation worker writes `assignments.csv` with exactly these columns and nothing else:

    cell_id              the obs_names of the cell, unique
    label                the population name this model gives the cell
    model_type           "partition" (k >= 2 discrete subsets) or "continuum" (one population)
    score                the cell's position on the MODEL'S OWN discriminating axis
    confidence           the model's own confidence in `label`, in [0, 1]
    forced_binary_call   the model's best two-way call IF FORCED to make one

`forced_binary_call` is the load-bearing column and the reason a per-cell comparison is possible
at all. A continuum model's scientific claim is that no boundary exists; asked where it would put
one anyway, it must answer, and must declare in `assignment_meta.json` that the answer is
arbitrary (`forced_cut_is_arbitrary: true`). Without that column, "two subsets" and "one
continuum" are not commensurable and a supervisor can only compare prose.

There is NO verdict column, by the same rule the Stage 3 gate enforces: a worker reports values,
a reviewer computes conclusions.

Sidecar `assignment_meta.json` carries what the table cannot: model name, the axis the score is
measured on, the forced cut and its rationale, the evidence the worker offers for its own model
class, the sha256 of the input embedding, and the seed.

Both workers are handed the SAME frozen embedding (`prepare_compartment`). That is a deliberate
scope choice, not an oversight: it isolates the disagreement to the model class. Two workers that
also preprocessed differently would disagree for reasons no supervisor could attribute.

Scope: CD8 only (campaign steering, Dec 2026). The exchange is exercised on the CD8 compartment
of GSE156728; no CD4 pipeline is built here.
"""
import hashlib
import json
import os

import numpy as np
import pandas as pd

ASSIGNMENT_COLUMNS = ["cell_id", "label", "model_type", "score", "confidence", "forced_binary_call"]
MODEL_TYPES = ("partition", "continuum")
# A worker may not declare its own verdict; supervisors and gates compute verdicts.
FORBIDDEN_ASSIGNMENT_COLUMNS = ("verdict", "pass", "passed", "outcome", "supported", "conclusion")

META_REQUIRED = ["model_type", "model_name", "population", "axis_description", "forced_cut",
                 "forced_cut_is_arbitrary", "forced_cut_rationale", "evidence_for_model_class",
                 "input_sha256", "seed", "n_cells"]

# Zheng et al. 2021 (Science 374:abe6474) CD8 meta.clusters that make up the exhausted
# compartment of GSE156728. c14 is the TCF7+ cluster whose status -- a discrete progenitor state
# or one end of a gradient -- is what the two workers answer differently. The published labels are
# used here to DEFINE THE INPUT POPULATION and, later, as an optional interpretive comparison.
# Campaign steering: agreement with another paper's labels is never a pass condition.
TEX_COMPARTMENT = ["CD8.c11.Tex.PDCD1", "CD8.c12.Tex.CXCL13",
                   "CD8.c13.Tex.myl12a", "CD8.c14.Tex.TCF7"]

# Conventional cytotoxic effector / effector-memory clusters, used only by the supervisor's
# question 2 (distinguish a candidate subset from effectors as well as from terminal cells).
EFFECTOR_COMPARTMENT = ["CD8.c06.Tem.GZMK", "CD8.c07.Temra.CX3CR1", "CD8.c05.Tem.CXCR5"]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def prepare_compartment(h5ad_path, out_path, clusters=None, n_hvg=2000, n_pcs=30, seed=0,
                        extra_clusters=None):
    """Frozen embedding of the exhausted compartment, shared by both workers.

    Raw counts -> CP10K -> log1p -> HVGs (seurat) -> scale(max 10) -> PCA(arpack).
    No batch correction: whether the structure the workers model is donor-driven is one of the
    things the commissioned follow-up tests, so correcting it away here would hide the answer.
    `extra_clusters` cells are carried in the same embedding but flagged `in_population=False`,
    so question 2 can compare against effectors without refitting anything.
    """
    import anndata as ad
    import scanpy as sc

    clusters = list(clusters or TEX_COMPARTMENT)
    extra = list(extra_clusters or [])
    a = ad.read_h5ad(h5ad_path, backed="r")
    mc = a.obs["meta.cluster"].astype(str)
    keep = mc.isin(clusters + extra).to_numpy()
    if "benchmark_role" in a.obs.columns:
        keep &= (a.obs["benchmark_role"].astype(str) == "development").to_numpy()
    a = a[keep].to_memory()
    a.obs["in_population"] = a.obs["meta.cluster"].astype(str).isin(clusters)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.raw = a
    sc.pp.highly_variable_genes(a, n_top_genes=n_hvg, flavor="seurat")
    hv = list(a.var_names[a.var.highly_variable])
    a = a[:, a.var.highly_variable].copy()
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=n_pcs, svd_solver="arpack", random_state=seed)
    a.uns["prep"] = {"clusters": clusters, "extra_clusters": extra, "n_hvg": n_hvg,
                     "n_pcs": n_pcs, "seed": seed, "source": os.path.basename(h5ad_path),
                     "n_hvg_kept": len(hv)}
    os.makedirs(os.path.dirname(os.path.abspath(out_path)) or ".", exist_ok=True)
    a.write_h5ad(out_path)
    return a


def write_assignment(df, meta, out_dir):
    """Write assignments.csv + assignment_meta.json after checking both against the contract."""
    problems = validate_assignment(df, meta)
    if problems:
        raise ValueError("assignment violates the contract: " + "; ".join(problems))
    os.makedirs(out_dir, exist_ok=True)
    p = os.path.join(out_dir, "assignments.csv")
    df[ASSIGNMENT_COLUMNS].to_csv(p, index=False)
    meta = dict(meta)
    meta["assignments_sha256"] = sha256_file(p)
    with open(os.path.join(out_dir, "assignment_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=2, sort_keys=True)
    return p


def validate_assignment(df, meta):
    """Return a list of contract violations; [] means the submission is comparable."""
    p = []
    extra = [c for c in df.columns if c not in ASSIGNMENT_COLUMNS]
    missing = [c for c in ASSIGNMENT_COLUMNS if c not in df.columns]
    if missing:
        p.append("missing columns %s" % missing)
    for c in extra:
        if str(c).lower() in FORBIDDEN_ASSIGNMENT_COLUMNS:
            p.append("self-declared verdict column %r: a worker reports values, not conclusions" % c)
        else:
            p.append("unexpected column %r" % c)
    if missing:
        return p
    if len(df) == 0:
        return p + ["empty assignment table"]
    if df.cell_id.duplicated().any():
        p.append("%d duplicated cell_id" % int(df.cell_id.duplicated().sum()))
    mt = set(df.model_type.astype(str))
    if len(mt) != 1 or not mt <= set(MODEL_TYPES):
        p.append("model_type must be a single value from %s, got %s" % (list(MODEL_TYPES), sorted(mt)))
    for col in ("score", "confidence"):
        v = pd.to_numeric(df[col], errors="coerce")
        if v.isna().any():
            p.append("%s has %d non-numeric or missing values" % (col, int(v.isna().sum())))
        elif col == "confidence" and (v.min() < 0 or v.max() > 1):
            p.append("confidence outside [0, 1]")
    if df.forced_binary_call.nunique() != 2:
        p.append("forced_binary_call must take exactly two values, got %s"
                 % sorted(set(df.forced_binary_call.astype(str)))[:5])
    if meta is not None:
        for k in META_REQUIRED:
            if k not in meta:
                p.append("assignment_meta.json missing %r" % k)
        if meta.get("model_type") == "continuum" and not meta.get("forced_cut_is_arbitrary"):
            p.append("a continuum model must declare forced_cut_is_arbitrary: true")
        if len(mt) == 1 and meta.get("model_type") not in mt:
            p.append("assignment_meta.json model_type %r disagrees with the table" % meta.get("model_type"))
    return p


def load_assignment(d):
    """Load one worker's submission directory. Raises on a contract violation (fail closed)."""
    ap = os.path.join(d, "assignments.csv")
    mp = os.path.join(d, "assignment_meta.json")
    for q in (ap, mp):
        if not os.path.exists(q):
            raise FileNotFoundError(q)
    df = pd.read_csv(ap)
    with open(mp) as fh:
        meta = json.load(fh)
    problems = validate_assignment(df, meta)
    if problems:
        raise ValueError("%s violates the assignment contract: %s" % (d, "; ".join(problems)))
    df["score"] = pd.to_numeric(df["score"])
    df["confidence"] = pd.to_numeric(df["confidence"])
    return df, meta


def unit_scale(x):
    x = np.asarray(x, float)
    lo, hi = np.nanmin(x), np.nanmax(x)
    return (x - lo) / (hi - lo) if hi > lo else np.zeros_like(x)


def diffusion_components(X, n_neighbors=30, n_comps=5):
    """Diffusion map coordinates of `X` (cells x features), returned as (cells, n_comps).

    Written out here rather than called from scanpy: `sc.pp.neighbors` raises
    `'csr_array' object has no attribute 'getnnz'` in the staged environment (scanpy/scipy
    sparse-container mismatch), and a continuum model that cannot run is not a fair opponent.
    The construction is the usual one (Coifman; Haghverdi 2016): adaptive Gaussian kernel with
    per-cell bandwidth = distance to the k-th neighbour, symmetrised, then the eigenvectors of
    the symmetric normalised transition matrix.
    """
    from scipy import sparse
    from scipy.sparse.linalg import eigsh
    from sklearn.neighbors import NearestNeighbors

    X = np.asarray(X, float)
    n = len(X)
    nn = NearestNeighbors(n_neighbors=min(n_neighbors + 1, n)).fit(X)
    dist, idx = nn.kneighbors(X)
    sigma = np.maximum(dist[:, -1], 1e-12)
    rows = np.repeat(np.arange(n), idx.shape[1])
    cols = idx.ravel()
    d2 = dist.ravel() ** 2
    vals = np.exp(-d2 / (sigma[rows] * sigma[cols]))
    W = sparse.coo_matrix((vals, (rows, cols)), shape=(n, n)).tocsr()
    W = (W + W.T) / 2.0
    deg = np.asarray(W.sum(1)).ravel()
    dinv = sparse.diags(1.0 / np.sqrt(np.maximum(deg, 1e-12)))
    M = dinv @ W @ dinv
    k = min(n_comps + 1, n - 1)
    vals_e, vecs = eigsh(M, k=k, which="LA")
    order = np.argsort(-vals_e)
    vecs = vecs[:, order]
    psi = vecs / np.where(np.abs(vecs[:, [0]]) < 1e-12, 1e-12, vecs[:, [0]])
    return psi[:, 1:n_comps + 1]


def _kde_n_modes(x, h, grid=512, lo=None, hi=None):
    """Number of modes of a Gaussian KDE of `x` at bandwidth `h`, via a binned FFT KDE."""
    x = np.asarray(x, float)
    lo = (x.min() - 3 * h) if lo is None else lo
    hi = (x.max() + 3 * h) if hi is None else hi
    edges = np.linspace(lo, hi, grid + 1)
    cnt, _ = np.histogram(x, bins=edges)
    centres = 0.5 * (edges[1:] + edges[:-1])
    d = centres - centres[grid // 2]
    k = np.exp(-0.5 * (d / h) ** 2)
    dens = np.fft.irfft(np.fft.rfft(cnt) * np.fft.rfft(np.fft.ifftshift(k)), n=grid)
    return int(np.sum((dens[1:-1] > dens[:-2]) & (dens[1:-1] >= dens[2:])))


def critical_bandwidth(x, n_modes=1, grid=512, iters=40):
    """Smallest Gaussian-KDE bandwidth at which `x` has at most `n_modes` modes."""
    x = np.asarray(x, float)
    s = float(np.std(x))
    lo, hi = 1e-6 * max(s, 1e-12), max(4 * s, 1e-6)
    while _kde_n_modes(x, hi, grid) > n_modes and hi < 1e4 * max(s, 1e-12):
        hi *= 2
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if _kde_n_modes(x, mid, grid) > n_modes:
            lo = mid
        else:
            hi = mid
    return hi


def silverman_test(x, n_modes=1, n_boot=200, seed=0, grid=512, max_n=4000):
    """Silverman's critical-bandwidth test. H0: the density has at most `n_modes` modes.

    The null here is UNIMODALITY, not normality. That distinction decides the question: a
    single-Gaussian null is rejected by skew or zero-inflation alone, which would make every
    gradient look like two states.

    Returns {p_value, critical_bandwidth, n_used, n_boot}. Small p = unimodality rejected.
    """
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) > max_n:
        x = rng.choice(x, size=max_n, replace=False)
    h = critical_bandwidth(x, n_modes=n_modes, grid=grid)
    v = float(np.var(x))
    xbar = float(np.mean(x))
    ge = 0
    for _ in range(n_boot):
        y = rng.choice(x, size=len(x), replace=True)
        eps = rng.standard_normal(len(x))
        ystar = xbar + (y - xbar + h * eps) / np.sqrt(1 + h * h / max(v, 1e-12))
        if critical_bandwidth(ystar, n_modes=n_modes, grid=grid) >= h:
            ge += 1
    return {"p_value": round((ge + 1) / (n_boot + 1), 4), "critical_bandwidth": float(h),
            "n_used": int(len(x)), "n_boot": int(n_boot),
            "null": "at most %d mode(s); rejection means the data are not unimodal" % n_modes}


def lda_axis(X, y):
    """Fisher direction between two groups, fitted in `X` (cells x features). Unit-norm."""
    X = np.asarray(X, float)
    y = np.asarray(y)
    g = sorted(set(y.tolist()))
    if len(g) != 2:
        raise ValueError("lda_axis needs exactly two groups, got %s" % g)
    m0, m1 = X[y == g[0]].mean(0), X[y == g[1]].mean(0)
    sw = np.cov(X[y == g[0]].T) * (np.sum(y == g[0]) - 1) + np.cov(X[y == g[1]].T) * (np.sum(y == g[1]) - 1)
    sw = sw / max(len(X) - 2, 1) + np.eye(X.shape[1]) * 1e-6
    w = np.linalg.solve(sw, m1 - m0)
    return w / np.linalg.norm(w), g
