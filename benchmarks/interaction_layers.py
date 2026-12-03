"""Interaction-layer infrastructure for Stage 3 (TF, cofactor, signalling, epigenetic layers).

WHAT THIS MODULE IS FOR
-----------------------
Stage 3 asks which regulatory relationships differ between T cell states. Answering
that requires two things that are constantly confused with each other, so this module
keeps them in separate columns and separate functions:

  1. EVIDENCE THAT A RELATIONSHIP EXISTS. Always a prior: a curated physical binding,
     a shared complex membership, an enzyme-substrate phosphorylation record, a
     TF-target regulation record. It comes from a database (here OmniPath, retrieved
     once and frozen in ``reference/interactions_human.csv``). It is NOT specific to
     any T cell subset, tissue, donor or disease. Nothing in a single-cell experiment
     can create such an edge, and nothing in a single-cell experiment can refute one.

  2. EVIDENCE THAT SOMETHING CHANGES BETWEEN SUBSETS. This is what the expression data
     can speak to, and only in one currency: the co-expression (or co-activity) of the
     two partners across biological replicates, compared between subsets.

THE GUARDRAIL - READ THIS BEFORE REPORTING ANY EDGE
---------------------------------------------------
scRNA-seq observes transcript abundance per cell. It does not observe binding, it does
not observe phosphorylation, it does not observe complex assembly, acetylation,
subcellular localisation, or protein abundance. Therefore:

  * A prior edge is NEVER subset-specific on its own. "PDCD1-PTPN11 is a TEX edge" is
    not a finding; the edge is in the database for every cell type in the organism.
  * A CHANGED CORRELATION IS NOT EVIDENCE OF A CHANGED INTERACTION. If corr(TOX, PDCD1)
    across donors is higher in TEX than in TRM, the supported statement is "the two
    transcripts co-vary across donors more strongly in TEX than in TRM". Whether the
    proteins interact more, less, or identically is untested. A changed correlation is
    consistent with a changed interaction, with a changed cell-state composition inside
    the subset, with a shared upstream driver, and with a detection-rate artefact.
  * Co-expression alone (``prior_source == 'none'``) is NOT an interaction at all. It is
    a statistical association between two transcripts. Edges of that provenance must be
    labelled ``evidence_type='coexpression_only'`` and may never be described as binding,
    signalling or regulation.

So the only claim this infrastructure can license is of the form:
    "<prior edge of type T, from source S> shows a change in transcript co-expression
     between subset A and subset B (delta_z = ..., permutation P = ..., n donors = ...),
     which makes it a candidate for an interaction that differs between the states, and
     which must be tested by <perturbation/assay>."
Anything stronger is an overclaim and the schema is designed to make it visible.

THE THIRD FAILURE MODE: STUDY BIAS
----------------------------------
Any method that scores proteins using a curated interaction database will rank
well-studied proteins highly, because they have more curated partners and more
references - independent of biology. ``study_bias_report`` is a scored control, not a
caveat: it takes a ranked gene list and tells you how much of the ranking is explained
by study volume, with a permutation null. Run it on every ranked output.

CONTENTS
--------
  validate_edge_table      - enforce the edge schema (evidence_type + prior_source + ...)
  load_interactions        - read the frozen reference, filtered by type / gene set
  annotate_node_layers     - assign genes to the four Stage 3 layers
  study_bias_report        - control 1: is this ranking explained by study volume?
  layer_ablation           - control 2: what did each evidence layer actually add?
  pseudobulk               - per-donor x subset pseudobulk (donor is the replicate)
  subset_specific_edge_test- the EXISTS-vs-CHANGES test, with paired permutation null
  expressed_edge_bound     - how many prior edges are even testable in this matrix

AUTHORSHIP / PROVENANCE
-----------------------
Priors: OmniPath (omnipathdb.org) - interactions, complexes, enzsub endpoints. The
retrieval date is carried in every row of the frozen reference and in
``reference/interactions_human_meta.json``.
"""
from __future__ import annotations

import os
import numpy as np
import pandas as pd
from scipy import stats

__all__ = [
    "EVIDENCE_TYPES", "EDGE_SCHEMA_REQUIRED", "EDGE_SCHEMA_SUBSET_TEST",
    "validate_edge_table", "load_interactions", "annotate_node_layers",
    "study_bias_report", "layer_ablation", "pseudobulk",
    "subset_specific_edge_test", "expressed_edge_bound", "benjamini_hochberg",
]

# ---------------------------------------------------------------- vocabulary

#: Closed vocabulary. Each value is a DIFFERENT KIND OF OBSERVATION and they are never
#: pooled into one undifferentiated "interaction" score. ``coexpression_only`` is the
#: one value that is not a prior - it is produced from data and is not an interaction.
EVIDENCE_TYPES = (
    "physical_binding",    # curated direct protein-protein interaction (literature)
    "ligand_receptor",     # curated ligand -> receptor pair
    "shared_complex",      # both proteins are subunits of the same annotated complex
    "tf_target",           # TF -> target gene transcriptional regulation (CollecTRI)
    "phosphorylation", "dephosphorylation",
    "acetylation", "deacetylation",
    "methylation", "demethylation",
    "ubiquitination", "deubiquitination",
    "sumoylation", "cleavage", "other_ptm",
    "coexpression_only",   # NOT A PRIOR, NOT AN INTERACTION. Data-derived association.
)

#: Evidence types that assert a direct physical event between the two proteins.
PHYSICAL_TYPES = ("physical_binding", "ligand_receptor", "shared_complex")
#: Evidence types that assert an enzymatic post-translational modification.
PTM_TYPES = ("phosphorylation", "dephosphorylation", "acetylation", "deacetylation",
             "methylation", "demethylation", "ubiquitination", "deubiquitination",
             "sumoylation", "cleavage", "other_ptm")

#: Every edge record must carry these. ``prior_source`` is 'none' for data-derived edges.
EDGE_SCHEMA_REQUIRED = ("gene_a", "gene_b", "evidence_type", "prior_source")
#: An edge that is claimed to DIFFER between subsets must additionally carry these.
EDGE_SCHEMA_SUBSET_TEST = ("subset_a", "subset_b", "statistic", "statistic_name",
                           "null_model", "n_perm", "p_perm", "n_replicates")

LAYER_DEFINITIONS = {
    "a_tf":        "transcription factors; TF-TF edges are the (a) layer",
    "b_cofactor":  "TF partners that are not themselves TFs: cofactors, carriers, chaperones",
    "c_signalling":"receptors, adaptors, kinases, phosphatases",
    "d_epigenetic":"chromatin / epigenetic regulators (Baxter screen universe)",
}


def validate_edge_table(df: pd.DataFrame, require_subset_test: bool = False) -> pd.DataFrame:
    """Enforce the edge schema. Raises ValueError on anything that would let an
    unlabelled or unsourced edge through.

    Parameters
    ----------
    df
        Edge table. Must contain ``gene_a``, ``gene_b``, ``evidence_type``,
        ``prior_source``.
    require_subset_test
        If True, also require the subset-specific statistic columns
        (:data:`EDGE_SCHEMA_SUBSET_TEST`). Use this for any table that is about to be
        read as "this relationship differs between states" - it is the mechanical
        version of the exists-versus-changes rule.

    Notes
    -----
    ``prior_source == 'none'`` is legal only together with
    ``evidence_type == 'coexpression_only'``, and vice versa. That pairing is what stops
    a data-derived association from being written down as if it were a curated
    interaction.
    """
    missing = [c for c in EDGE_SCHEMA_REQUIRED if c not in df.columns]
    if missing:
        raise ValueError(f"edge table missing required columns: {missing}")
    bad = sorted(set(df["evidence_type"]) - set(EVIDENCE_TYPES))
    if bad:
        raise ValueError(f"evidence_type values outside the closed vocabulary: {bad}")
    ps = df["prior_source"].astype(str)
    et = df["evidence_type"].astype(str)
    n1 = int(((ps == "none") & (et != "coexpression_only")).sum())
    n2 = int(((ps != "none") & (et == "coexpression_only")).sum())
    if n1:
        raise ValueError(f"{n1} edges have prior_source='none' but a prior evidence_type")
    if n2:
        raise ValueError(f"{n2} edges are coexpression_only but claim a prior_source")
    if require_subset_test:
        miss2 = [c for c in EDGE_SCHEMA_SUBSET_TEST if c not in df.columns]
        if miss2:
            raise ValueError(
                "table claims subset specificity but lacks its statistic and null: "
                f"{miss2}. A prior edge is never subset-specific on its own.")
    return df


# ---------------------------------------------------------------- loading

def resolve_reference(path):
    """Find a reference table whose default is written as a repo-relative path.

    The big reference tables do not live in git -- `interactions_human.csv` is 66 MB -- so they
    are staged under $TCELL_DATA instead, and a bare relative default only worked when the
    process happened to run from the repo root with the file present. Tried in order:
    an absolute path as given, $TCELL_DATA/<path>, $CAMPAIGN_REPO/<path>, <repo root>/<path>,
    then the path relative to the current directory. Raises naming every location tried, because
    "No such file" on a bare relative path tells a worker nothing about where it should have been.
    """
    if os.path.isabs(path):
        if os.path.exists(path):
            return path
        raise FileNotFoundError("reference table not found at %s" % path)
    here = os.path.dirname(os.path.abspath(__file__))
    tried = []
    for root in (os.environ.get("TCELL_DATA"), os.environ.get("CAMPAIGN_REPO"),
                 os.path.dirname(here), os.getcwd()):
        if not root:
            continue
        cand = os.path.join(root, path)
        tried.append(cand)
        if os.path.exists(cand):
            return cand
    raise FileNotFoundError(
        "reference table %r not found. Tried: %s. Large reference tables are staged under "
        "$TCELL_DATA/reference/, not committed to the repo; export TCELL_DATA or pass an "
        "absolute path." % (path, "; ".join(tried)))


def load_interactions(path="reference/interactions_human.csv", evidence_types=None,
                      genes=None, both_partners_in_genes=True, min_references=0):
    """Load the frozen OmniPath-derived edge table.

    Parameters
    ----------
    evidence_types : iterable of str, optional
        Restrict to these evidence types (members of :data:`EVIDENCE_TYPES`).
    genes : iterable of str, optional
        Restrict to edges touching these gene symbols.
    both_partners_in_genes : bool
        If True (default) both partners must be in ``genes``; if False, one is enough.
    min_references : int
        Drop edges supported by fewer than this many distinct PMIDs. Note that complex-
        and resource-derived edges can legitimately have 0 PMIDs, so a nonzero value
        here silently removes whole resources - it is off by default.
    """
    df = pd.read_csv(resolve_reference(path), low_memory=False)
    df["pmids"] = df["pmids"].fillna("")
    df["sources"] = df["sources"].fillna("")
    if evidence_types is not None:
        df = df[df.evidence_type.isin(list(evidence_types))]
    if genes is not None:
        gs = set(genes)
        m = df.gene_a.isin(gs) & df.gene_b.isin(gs) if both_partners_in_genes \
            else df.gene_a.isin(gs) | df.gene_b.isin(gs)
        df = df[m]
    if min_references:
        df = df[df.n_references >= min_references]
    return df.reset_index(drop=True)


def annotate_node_layers(genes, tf_set=(), epi_set=(), signalling_set=()):
    """Assign each gene to the four Stage 3 layers.

    The four layers are defined by NODE ROLE, not by evidence type: the same
    ``physical_binding`` edge is a layer-(a) edge between two TFs, a layer-(b) edge
    between a TF and a carrier protein, and a layer-(c) edge between two kinases. A gene
    can belong to more than one layer (many chromatin regulators are also TFs); the
    returned frame therefore uses boolean columns rather than a single assignment.
    """
    g = pd.Index(sorted(set(genes)), name="gene")
    out = pd.DataFrame(index=g)
    out["is_tf"] = g.isin(set(tf_set))
    out["is_epigenetic"] = g.isin(set(epi_set))
    out["is_signalling"] = g.isin(set(signalling_set))
    out["is_cofactor_candidate"] = ~(out.is_tf | out.is_signalling)
    return out.reset_index()


# ---------------------------------------------------------------- control 1: study bias

def _spearman(x, y):
    if len(x) < 3:
        return np.nan
    return stats.spearmanr(x, y).statistic


def study_bias_report(ranked_genes, bias_table, universe=None, n_perm=10000,
                      top_k=None, top_decile_col="top_decile_pmids",
                      degree_col="degree_total_distinct_partners",
                      pmid_col="n_distinct_pmids", seed=0, rank_is_best_first=True):
    """Scored control: how much of a ranking is explained by how well studied the genes are?

    A method that scores proteins against a curated interaction database will favour
    proteins with many curated partners and many papers, whether or not it has found any
    biology. This function makes that detectable **from the method's output alone**.

    Parameters
    ----------
    ranked_genes : sequence of str
        The method's ranked output, best first (set ``rank_is_best_first=False`` if worst
        first). Duplicates are dropped keeping the first occurrence.
    bias_table : DataFrame
        ``reference/protein_study_bias.csv``.
    universe : sequence of str, optional
        The genes the method COULD have ranked. This is the correct null for the
        enrichment test and it changes the answer a lot: a scorer restricted to 220
        chromatin regulators must be compared against those 220, not against all 18k
        proteins. Defaults to the ranked list itself for the rank-correlation tests and
        to the bias table for the enrichment test, with a warning in the returned dict.
    n_perm : int
        Permutations for both nulls. The empirical-P resolution floor is 1/(n_perm+1);
        a reported P of 1e-4 at n_perm=10000 means "at the floor", not "1e-4".
    top_k : int, optional
        Size of the "top of the ranking" used for the enrichment test. Default
        ``max(10, 10% of the ranked list)``.

    Returns
    -------
    dict with
        ``spearman_rank_vs_degree`` / ``spearman_rank_vs_pmids`` - Spearman rho between
        rank position (1 = best) and the study-volume measure. A STRONG NEGATIVE rho
        (better rank <-> more studied) is the failure signature.
        ``p_perm_*`` - two-sided permutation P for each rho.
        ``topdecile_observed`` / ``topdecile_expected`` / ``topdecile_fold`` /
        ``p_perm_topdecile`` - enrichment of the top-``top_k`` of the ranking for genes
        in the top study-volume decile of the universe.
        ``n_ranked_with_bias_data`` - genes that could be scored at all.
        ``verdict`` - a short string; see ``_bias_verdict``.

    Interpretation
    --------------
    rho is computed with rank position, so a rho of -0.6 vs PMID count means the
    best-ranked genes are the most-cited genes. There is no universal threshold: report
    the number next to the biology and treat |rho| > 0.3 with P < 0.05 as "this ranking
    needs a study-volume-matched control before it is believed".
    """
    rng = np.random.default_rng(seed)
    bias = bias_table.set_index("gene")
    ranked = list(dict.fromkeys(ranked_genes))
    if not rank_is_best_first:
        ranked = ranked[::-1]
    present = [g for g in ranked if g in bias.index]
    pos = np.arange(1, len(present) + 1, dtype=float)   # 1 = best
    deg = bias.loc[present, degree_col].to_numpy(float)
    pmd = bias.loc[present, pmid_col].to_numpy(float)

    out = {"n_ranked": len(ranked), "n_ranked_with_bias_data": len(present),
           "n_perm": int(n_perm), "p_resolution_floor": 1.0 / (n_perm + 1)}
    for name, vec in (("degree", deg), ("pmids", pmd)):
        rho = _spearman(pos, vec)
        if np.isnan(rho):
            out[f"spearman_rank_vs_{name}"] = np.nan
            out[f"p_perm_rank_vs_{name}"] = np.nan
            continue
        null = np.array([_spearman(pos, rng.permutation(vec)) for _ in range(min(n_perm, 2000))])
        out[f"spearman_rank_vs_{name}"] = float(rho)
        out[f"p_perm_rank_vs_{name}"] = float((1 + np.sum(np.abs(null) >= abs(rho))) / (len(null) + 1))

    # ---- top-decile enrichment, against the universe the method could have ranked
    warn = None
    if universe is None:
        universe = bias.index.tolist()
        warn = ("universe not supplied; enrichment null drawn from the whole bias table. "
                "Pass the genes the method could actually have ranked.")
    uni = [g for g in dict.fromkeys(universe) if g in bias.index]
    k = int(top_k) if top_k else max(10, int(round(0.10 * len(present))))
    k = min(k, len(present))
    flag = bias.loc[uni, top_decile_col].to_numpy(bool)
    # recompute the decile WITHIN the universe - a restricted universe has its own deciles
    uni_pmids = bias.loc[uni, pmid_col].to_numpy(float)
    thr = np.quantile(uni_pmids, 0.9) if len(uni_pmids) else np.inf
    flag_uni = uni_pmids >= thr
    idx = {g: i for i, g in enumerate(uni)}
    top = [g for g in present[:k] if g in idx]
    obs = int(sum(flag_uni[idx[g]] for g in top))
    if len(top) and len(uni):
        null = rng.random((n_perm, len(uni))).argsort(axis=1)[:, :len(top)]
        nullcount = flag_uni[null].sum(axis=1)
        exp = float(nullcount.mean())
        p = float((1 + np.sum(nullcount >= obs)) / (n_perm + 1))
    else:
        exp, p = np.nan, np.nan
    out.update(top_k=k, n_top_scored=len(top), topdecile_observed=obs,
               topdecile_expected=exp,
               topdecile_fold=(obs / exp if exp else np.nan),
               p_perm_topdecile=p, universe_size=len(uni),
               universe_top_decile_pmid_threshold=float(thr) if np.isfinite(thr) else np.nan,
               universe_warning=warn, top_decile_global_flag_used=bool(flag.any()))
    out["verdict"] = _bias_verdict(out)
    return out


def _bias_verdict(r):
    """Three-way call on a :func:`study_bias_report` result. Deliberately blunt."""
    rho_p = r.get("spearman_rank_vs_pmids", np.nan)
    p_p = r.get("p_perm_rank_vs_pmids", np.nan)
    fold = r.get("topdecile_fold", np.nan)
    pf = r.get("p_perm_topdecile", np.nan)
    hits = []
    if np.isfinite(rho_p) and rho_p < -0.3 and np.isfinite(p_p) and p_p < 0.05:
        hits.append(f"rank correlates with citation count (rho={rho_p:.2f}, P={p_p:.3g})")
    if np.isfinite(fold) and fold > 1.5 and np.isfinite(pf) and pf < 0.05:
        hits.append(f"top of ranking enriched {fold:.1f}x for best-studied decile (P={pf:.3g})")
    if not hits:
        return "no detectable study-volume bias at the tested thresholds"
    return "STUDY-VOLUME BIAS DETECTED: " + "; ".join(hits)


# ---------------------------------------------------------------- control 2: layer ablation

def layer_ablation(score_fn, edges, layers=None, layer_col="evidence_type",
                   metric_name="score", keep_full=True):
    """Re-run a scoring function with one evidence layer removed at a time.

    ``score_fn(edge_subtable) -> float | dict`` must be deterministic and must accept an
    edge table with the same columns as ``edges``. Returning a dict lets several metrics
    be tracked at once; every key becomes a column.

    Returns a DataFrame with one row per ablation (plus the full model), columns
    ``removed_layer``, ``n_edges_in_subset``, the metric(s), and ``delta_<metric>`` =
    (ablated - full). A layer whose removal gives delta == 0 contributed nothing to that
    metric, and that is a reportable outcome - it is the only way to tell an informative
    evidence layer from a decorative one.

    Notes
    -----
    This is leave-one-layer-out, not a Shapley decomposition: with correlated layers
    (``shared_complex`` and ``physical_binding`` overlap heavily) each marginal
    contribution can be near zero even though the union matters. Read a row of zeros as
    "redundant with the other layers", not as "uninformative in isolation". For the
    latter, call with ``layers`` set to the complement sets yourself.
    """
    layers = list(layers) if layers is not None else sorted(edges[layer_col].unique())

    def _as_dict(v):
        return dict(v) if isinstance(v, dict) else {metric_name: float(v)}

    full = _as_dict(score_fn(edges))
    rows = []
    if keep_full:
        rows.append({"removed_layer": "<none: full model>", "n_edges_in_subset": len(edges), **full})
    for lay in layers:
        sub = edges[edges[layer_col] != lay]
        rows.append({"removed_layer": lay, "n_edges_in_subset": len(sub),
                     **_as_dict(score_fn(sub))})
    out = pd.DataFrame(rows)
    for k in full:
        out[f"delta_{k}"] = out[k] - full[k]
    return out


# ---------------------------------------------------------------- exists vs changes

def pseudobulk(adata, donor_key, subset_key, genes=None, min_cells=20,
               subsets=None, layer=None):
    """Per-donor x subset pseudobulk, log1p counts-per-10k. Donor is the replicate.

    Sums raw counts over the cells of each (donor, subset) group, normalises each group
    to 10,000 counts and log1p-transforms.

    ``genes`` SELECTS OUTPUT COLUMNS ONLY. The CP10K denominator is always the full library
    size over every gene in ``adata``, so passing a focused panel returns the same values as
    passing nothing and slicing the result. This was not true before 2026-12-03: the denominator
    was the sum over the supplied genes, so a short list renormalised every value against itself
    and could reverse the sign of a per-gene effect. Groups with fewer than ``min_cells`` cells are
    dropped: below roughly 20 cells a pseudobulk profile is dominated by the few cells in
    it and the per-donor correlation that the subset test computes becomes a measure of
    sampling noise.

    Returns
    -------
    pb : DataFrame
        Index ``MultiIndex[donor, subset]``, columns = genes, values = log1p CP10K.
    info : DataFrame
        One row per retained group with its cell count, plus the detection fraction
        (share of cells with a nonzero count) for every gene, returned separately as
        ``info.attrs['detect']``.
    """
    import scipy.sparse as sp
    X = adata.layers[layer] if layer else adata.X
    var = list(adata.var_names)
    keep = None
    if genes is not None:
        # Record the columns but DO NOT subset X yet. CP10K's denominator is the library size,
        # which is the sum over ALL genes; subsetting first would renormalise every value against
        # whatever list the caller passed. Measured on identical cells, a 36-gene panel vs the
        # full 11,247-gene universe: TOX +0.484 vs +1.999, BATF +0.218 vs +2.014, and STAT3
        # REVERSED SIGN, -0.879 vs +1.783. That silently turned a surviving population into an
        # apparent refutation, and the numbers looked plausible either way.
        keep = [i for i, g in enumerate(var) if g in set(genes)]
        var = [var[i] for i in keep]
    obs = adata.obs
    d = obs[donor_key].astype(str).to_numpy()
    s = obs[subset_key].astype(str).to_numpy()
    if subsets is not None:
        m = np.isin(s, list(subsets))
        X, d, s = X[m], d[m], s[m]
    keys = pd.MultiIndex.from_arrays([d, s])
    uk = keys.unique()
    rows, dets, meta = [], [], []
    Xc = sp.csr_matrix(X) if sp.issparse(X) else np.asarray(X)
    for don, sub in uk:
        m = (d == don) & (s == sub)
        n = int(m.sum())
        if n < min_cells:
            continue
        sl = Xc[m]
        tot = np.asarray(sl.sum(axis=0)).ravel()
        nz = np.asarray((sl > 0).sum(axis=0)).ravel() / n
        lib = max(tot.sum(), 1)              # library size over ALL genes, before any subsetting
        if keep is not None:
            tot, nz = tot[keep], nz[keep]
        cp10k = tot / lib * 1e4
        rows.append(np.log1p(cp10k))
        dets.append(nz)
        meta.append((don, sub, n))
    if not rows:
        # Every group fell below min_cells. Return empty frames with the right columns rather
        # than letting np.vstack raise "need at least one array to concatenate", which says
        # nothing about the cause.
        idx = pd.MultiIndex.from_arrays([[], []], names=["donor", "subset"])
        pb = pd.DataFrame(np.empty((0, len(var))), index=idx, columns=var)
        info = pd.DataFrame(columns=["donor", "subset", "n_cells"])
        info.attrs["detect"] = pd.DataFrame(np.empty((0, len(var))), index=idx, columns=var)
        return pb, info
    idx = pd.MultiIndex.from_tuples([(m[0], m[1]) for m in meta], names=["donor", "subset"])
    pb = pd.DataFrame(np.vstack(rows), index=idx, columns=var)
    info = pd.DataFrame(meta, columns=["donor", "subset", "n_cells"])
    info.attrs["detect"] = pd.DataFrame(np.vstack(dets), index=idx, columns=var)
    return pb, info


# ---------------------------------------------------------------------------
# Coverage: why a relationship is absent from a result
# ---------------------------------------------------------------------------
# An absence has at least four causes that lead to DIFFERENT conclusions, and collapsing them
# into one "no hit" column is the most common way a map misleads. Measured example from the
# Dec 3 dry run: TOX and BATF have ZERO curated OmniPath edges onto the 30-gene receptor panel.
# That is NOT_COVERED -- a statement about the database -- and reads exactly like a biological
# negative if the status is not recorded.
COVERAGE_STATUS = (
    "NOT_COVERED",             # no resource has a record of this relationship at all
    "NOT_EVALUABLE",           # a record exists, but this assay cannot test the proposed claim
                               # (e.g. scRNA cannot see a transport protein changing a TF's
                               # nuclear localisation; the transcripts can be identical while
                               # the mechanism operates)
    "EVALUATED_NO_DIFFERENCE",  # tested with adequate power, no difference detected
    "EVIDENCE_AGAINST",        # independent evidence argues against the proposed difference
    "DIFFERENCE_DETECTED",     # tested, difference detected
)


def coverage_funnel(eligible, evaluable, recovered, source=None, known_positives=None,
                    positives_recovered=None):
    """The eligible -> evaluable -> recovered funnel for one evidence source.

    Report this BEFORE interpreting any absence. `eligible` is how many candidate regulators or
    interactions were in scope; `evaluable` how many the method could actually assess; `recovered`
    how many it called. A method that evaluates 11 of 34 candidates has a ceiling of 0.32 and a
    "recall" quoted against 34 is not a recall -- it is a coverage statement wearing a recall's
    clothes.

    `known_positives` / `positives_recovered` calibrate the source: relationships already
    established in the literature that this source SHOULD return. A source that misses most of
    them has not produced evidence of absence for anything else.

    These numbers are DIAGNOSTIC. They are reported, never used to gate: a novel finding in a
    poorly covered corner is still a finding, and must be able to advance while carrying its
    coverage honestly.
    """
    eligible, evaluable, recovered = int(eligible), int(evaluable), int(recovered)
    if not 0 <= recovered <= evaluable <= eligible:
        raise ValueError(
            "coverage funnel must be nested 0 <= recovered (%d) <= evaluable (%d) <= eligible "
            "(%d); a method cannot recover more than it could evaluate, nor evaluate more than "
            "was in scope" % (recovered, evaluable, eligible))
    out = {
        "source": source,
        "n_eligible": eligible,
        "n_evaluable": evaluable,
        "n_recovered": recovered,
        "evaluable_fraction": round(evaluable / eligible, 4) if eligible else None,
        "ceiling": round(evaluable / eligible, 4) if eligible else None,
        "recovered_of_eligible": round(recovered / eligible, 4) if eligible else None,
        "recovered_of_evaluable": round(recovered / evaluable, 4) if evaluable else None,
        "n_not_evaluable": eligible - evaluable,
    }
    if known_positives is not None:
        kp, pr = int(known_positives), int(positives_recovered or 0)
        if not 0 <= pr <= kp:
            raise ValueError("positives_recovered (%d) must be within 0..known_positives (%d)"
                             % (pr, kp))
        out["known_positives"] = kp
        out["positives_recovered"] = pr
        out["calibration_recall"] = round(pr / kp, 4) if kp else None
    return out


def benjamini_hochberg(p):
    """BH FDR. NaNs propagate as NaN and are excluded from the ranking."""
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    pv = p[ok]
    n = pv.size
    if n == 0:
        return q
    o = np.argsort(pv)
    ranked = pv[o] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(ranked, 0, 1)
    q[ok] = out
    return q


def _corr_cols(R):
    """Column-standardise then dot: Pearson r between every pair of columns of R."""
    Z = R - R.mean(axis=0, keepdims=True)
    sd = Z.std(axis=0, ddof=0, keepdims=True)
    sd[sd == 0] = np.nan
    return Z / sd


def subset_specific_edge_test(pb, edges, subset_a, subset_b, n_perm=1000, seed=0,
                              method="spearman", min_donors=5, detect=None):
    """THE EXISTS-VERSUS-CHANGES TEST.

    For each PRIOR edge, ask whether the two partners' transcripts co-vary differently
    across donors in ``subset_a`` than in ``subset_b``. The edge's existence is taken
    from the database and is never tested here; what is tested is a change.

    Design
    ------
    * Donor is the replicate. Each donor contributes exactly one pseudobulk vector per
      subset, so the two subsets are PAIRED within donor and only donors with both are
      used.
    * Statistic: ``delta_z = atanh(r_a) - atanh(r_b)``, with r the across-donor
      correlation of the two partners' pseudobulk expression inside each subset
      (Spearman by default - pseudobulk expression is heavy-tailed and a single
      high-depth donor otherwise sets the Pearson value).
    * Null: paired label flip. For each permutation a random subset of donors has its two
      labels swapped, and the whole statistic is recomputed - ranks included. This holds
      donor identity, library depth and the number of donors fixed, and destroys only the
      association between the pseudobulk vector and the subset it came from. The same
      flip pattern is used for every edge within a permutation, so the cross-edge
      correlation structure is preserved.
    * Two-sided empirical P with the +1 correction; the resolution floor is
      1/(``n_perm``+1) and is returned in the frame.
    * BH q-values across the edges tested in this call.

    Returns
    -------
    DataFrame with one row per edge, carrying ``evidence_type`` and ``prior_source``
    through unchanged, plus ``r_<a>``, ``r_<b>``, ``delta_z``, ``p_perm``, ``q_bh``,
    ``n_donors``, mean expression and (if ``detect`` given) detection fraction of each
    partner in each subset, ``statistic_name``, ``null_model``, ``n_perm``,
    ``n_replicates``, ``subset_a``, ``subset_b`` - i.e. everything
    :func:`validate_edge_table` demands of a subset-specificity claim.

    What a significant row does and does not mean
    ---------------------------------------------
    It means: the two transcripts' across-donor covariation differs between the two
    states. It does NOT mean the interaction differs, because this assay cannot see the
    interaction. Confounds that produce the same signal: different sub-state composition
    within the two subsets, a shared upstream regulator, different detection rates at
    different sequencing depth, and differing donor coverage. Treat a hit as a
    perturbation hypothesis, not as a result.
    """
    rng = np.random.default_rng(seed)
    pb = pb.sort_index()
    donors_a = set(pb.xs(subset_a, level="subset").index)
    donors_b = set(pb.xs(subset_b, level="subset").index)
    donors = sorted(donors_a & donors_b)
    if len(donors) < min_donors:
        raise ValueError(f"only {len(donors)} donors have both {subset_a} and {subset_b}; "
                         f"min_donors={min_donors}")
    A = pb.loc[[(d, subset_a) for d in donors]].to_numpy(float)
    B = pb.loc[[(d, subset_b) for d in donors]].to_numpy(float)
    col = {g: i for i, g in enumerate(pb.columns)}
    e = edges[edges.gene_a.isin(col) & edges.gene_b.isin(col)].reset_index(drop=True)
    if not len(e):
        raise ValueError("no edge has both partners in the pseudobulk matrix")
    ia = e.gene_a.map(col).to_numpy()
    ib = e.gene_b.map(col).to_numpy()
    nD = len(donors)

    def stat(Xa, Xb):
        if method == "spearman":
            Ra = stats.rankdata(Xa, axis=0)
            Rb = stats.rankdata(Xb, axis=0)
        else:
            Ra, Rb = Xa, Xb
        Za, Zb = _corr_cols(Ra), _corr_cols(Rb)
        ra = np.nansum(Za[:, ia] * Za[:, ib], axis=0) / nD
        rb = np.nansum(Zb[:, ia] * Zb[:, ib], axis=0) / nD
        ra = np.clip(ra, -0.999, 0.999)
        rb = np.clip(rb, -0.999, 0.999)
        bad = (~np.isfinite(Za[:, ia]).all(0)) | (~np.isfinite(Za[:, ib]).all(0)) | \
              (~np.isfinite(Zb[:, ia]).all(0)) | (~np.isfinite(Zb[:, ib]).all(0))
        d = np.arctanh(ra) - np.arctanh(rb)
        d[bad] = np.nan
        return ra, rb, d

    ra, rb, obs = stat(A, B)
    null = np.empty((n_perm, len(e)))
    for i in range(n_perm):
        flip = rng.random(nD) < 0.5
        Xa = np.where(flip[:, None], B, A)
        Xb = np.where(flip[:, None], A, B)
        null[i] = stat(Xa, Xb)[2]
    with np.errstate(invalid="ignore"):
        ge = np.nansum(np.abs(null) >= np.abs(obs)[None, :], axis=0)
        nval = np.sum(np.isfinite(null), axis=0)
    p = (1 + ge) / (nval + 1)
    p[~np.isfinite(obs)] = np.nan

    out = e.copy()
    out[f"r_{subset_a}"] = ra
    out[f"r_{subset_b}"] = rb
    out["delta_z"] = obs
    out["p_perm"] = p
    out["q_bh"] = benjamini_hochberg(p)
    out[f"mean_expr_a_{subset_a}"] = A[:, ia].mean(0)
    out[f"mean_expr_b_{subset_a}"] = A[:, ib].mean(0)
    out[f"mean_expr_a_{subset_b}"] = B[:, ia].mean(0)
    out[f"mean_expr_b_{subset_b}"] = B[:, ib].mean(0)
    if detect is not None:
        dA = detect.loc[[(d, subset_a) for d in donors]].to_numpy(float)
        dB = detect.loc[[(d, subset_b) for d in donors]].to_numpy(float)
        out[f"detect_a_{subset_a}"] = dA[:, ia].mean(0)
        out[f"detect_b_{subset_a}"] = dA[:, ib].mean(0)
        out[f"detect_a_{subset_b}"] = dB[:, ia].mean(0)
        out[f"detect_b_{subset_b}"] = dB[:, ib].mean(0)
    out["subset_a"] = subset_a
    out["subset_b"] = subset_b
    out["statistic"] = obs
    out["statistic_name"] = f"delta_fisher_z_{method}_coexpression_across_donors"
    out["null_model"] = "paired_donor_label_flip"
    out["n_perm"] = n_perm
    out["n_replicates"] = nD
    out["n_donors"] = nD
    out["p_resolution_floor"] = 1.0 / (n_perm + 1)
    out["claim_scope"] = ("transcript co-expression differs between subsets; "
                          "NOT evidence that the interaction itself differs")
    return out


def expressed_edge_bound(edges, detect, subsets, min_detect=0.05):
    """How many prior edges are testable at all in this expression matrix.

    An edge can only be tested if both partners are detected. This number bounds
    everything downstream: with 40,000 prior edges and 300 testable ones, the method's
    reach is 300, and any statement about "the interactome of state X" is a statement
    about those 300.

    ``detect`` is the per-(donor, subset) detection-fraction frame from :func:`pseudobulk`
    (``info.attrs['detect']``). A gene counts as detected if its MEDIAN across-donor
    detection fraction is >= ``min_detect`` in EVERY subset in ``subsets`` - requiring it
    in both states avoids counting an edge as testable when one partner is absent from
    one of the two states being compared.

    Returns ``(n_testable, summary_dict)``.
    """
    med = {s: detect.xs(s, level="subset").median(axis=0) for s in subsets}
    ok = None
    for s in subsets:
        v = med[s] >= min_detect
        ok = v if ok is None else (ok & v)
    good = set(ok.index[ok.to_numpy()])
    m = edges.gene_a.isin(good) & edges.gene_b.isin(good)
    present = set(detect.columns)
    summary = dict(
        min_detect=min_detect, subsets=list(subsets),
        n_edges_in=len(edges),
        n_edges_both_partners_in_matrix=int((edges.gene_a.isin(present) &
                                             edges.gene_b.isin(present)).sum()),
        n_edges_testable=int(m.sum()),
        n_genes_detected=len(good),
        frac_edges_testable=float(m.mean()) if len(edges) else np.nan,
    )
    return int(m.sum()), summary
