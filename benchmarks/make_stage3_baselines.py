#!/usr/bin/env python3
"""Build and score the Stage 3 reference baselines.

Three baselines, mirroring the three Stage 2 baselines:

  prior_random    TFs drawn at random from the expressed TF universe. Floor.
  expression_z    Chung's own human-conservation procedure: mean logCPM per
                  state, z-scored across states, TF assigned to its argmax
                  state. This is the method Chung used for Fig 5g / ED Fig 9d
                  and reproduces their 24/34 on this data.
  marker_prior    CollecTRI prior-based TF activity (decoupler ULM) per state.

Each writes a submission directory consumable by score3.py.
"""
import os
import json, os, sys
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

DATA = os.environ.get("TCELL_DATA",
                      "/Users/trentoncampos/Documents/tcell-exhaustion-data")
ZHENG = f"{DATA}/benchmarks/GSE156728/GSE156728_CD8T_development.h5ad"
SEED = 20261207
N_PERM = 200

# Zheng meta.cluster -> Chung's six human categories (Chung Methods, "TF gene
# expression comparison across human CD8+ T cell states"). ISG and MAIT dropped.
CHUNG_CAT = {
    "CD8.c01.Tn.MAL": "naive",
    "CD8.c02.Tm.IL7R": "TM", "CD8.c03.Tm.RPS12": "TM",
    "CD8.c04.Tm.CD52": "TM", "CD8.c17.Tm.NME1": "TM",
    "CD8.c05.Tem.CXCR5": "TEM", "CD8.c06.Tem.GZMK": "TEM",
    "CD8.c07.Temra.CX3CR1": "TEM",
    "CD8.c08.Tk.TYROBP": "TK", "CD8.c09.Tk.KIR2DL4": "TK",
    "CD8.c10.Trm.ZNF683": "TRM",
    "CD8.c11.Tex.PDCD1": "TEX", "CD8.c12.Tex.CXCL13": "TEX",
    "CD8.c13.Tex.myl12a": "TEX", "CD8.c14.Tex.TCF7": "TEX",
}
# Chung category -> score3.py STATES vocabulary
TO_STATE = {"naive": "naive", "TM": "tcm", "TEM": "tem",
            "TK": "other", "TRM": "trm", "TEX": "tex"}
CATS = ["naive", "TM", "TEM", "TK", "TRM", "TEX"]


def ref_tf_universe(ref):
    s = set()
    for v in ref.tf_human.dropna():
        s.update(x for x in str(v).split(";") if x)
    return s


def group_zscores(X, codes, ncat):
    """Mean per category then z-score across categories. X is cells x genes."""
    M = np.zeros((ncat, X.shape[1]), dtype=np.float64)
    for c in range(ncat):
        m = codes == c
        if m.sum():
            M[c] = np.asarray(X[m].mean(axis=0)).ravel()
    mu, sd = M.mean(axis=0), M.std(axis=0)
    sd[sd == 0] = np.nan
    return (M - mu) / sd          # ncat x genes


def argmax_cats(Z, cats):
    """Category of the max z per column; NaN columns resolve to -inf, not an error."""
    return np.asarray(cats)[np.nan_to_num(Z, nan=-np.inf).argmax(axis=0)]


def write_submission(outdir, calls, contrast, nulls=None, replication=None,
                     receptor=None, shortlist=None):
    os.makedirs(outdir, exist_ok=True)
    calls.to_csv(f"{outdir}/tf_calls.csv", index=False)
    contrast.to_csv(f"{outdir}/tf_texterm_vs_trm.csv", index=False)
    if nulls is not None:
        json.dump({"n_permutations": len(nulls), "recalls": [float(x) for x in nulls]},
                  open(f"{outdir}/null_recalls.json", "w"))
    if replication is not None:
        replication.to_csv(f"{outdir}/replication.csv", index=False)
    if receptor is not None:
        receptor.to_csv(f"{outdir}/tf_receptor_edges.csv", index=False)
    if shortlist is not None:
        shortlist.to_csv(f"{outdir}/shortlist.csv", index=False)


def main():
    rng = np.random.default_rng(SEED)
    ref = pd.read_csv("chung_tf_reference.csv")
    universe_ref = ref_tf_universe(ref)
    # Mouse TF -> human orthologs. One mouse TF = one unit (matches score3.py),
    # so Zfp324 -> ZNF324;ZNF324B does not inflate the 34 denominator.
    texterm_map = {}
    for mouse, v in zip(ref.loc[ref.texterm_singletasker.astype(bool), "tf_mouse"],
                        ref.loc[ref.texterm_singletasker.astype(bool), "tf_human"]):
        hs = {x.strip().upper() for x in str(v).split(";") if x and str(v) != "nan"}
        if hs:
            texterm_map[mouse] = hs

    def recall_of(called):
        called = {c.upper() for c in called}
        return sum(bool(hs & called) for hs in texterm_map.values()) / len(texterm_map)

    print("loading Zheng development split ...", flush=True)
    a = ad.read_h5ad(ZHENG)
    a.obs["cat"] = a.obs["meta.cluster"].map(CHUNG_CAT)
    a = a[a.obs.cat.notna()].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    codes = pd.Categorical(a.obs.cat, categories=CATS).codes
    print(f"  {a.n_obs} cells, categories {dict(pd.Series(a.obs.cat).value_counts())}", flush=True)

    # Restrict to the reference TFs that are actually measured.
    tf_cols = [g for g in a.var_names if g in universe_ref]
    Xtf = a[:, tf_cols].X
    Xtf = Xtf.toarray() if hasattr(Xtf, "toarray") else np.asarray(Xtf)
    print(f"  reference TFs measured: {len(tf_cols)} of {len(universe_ref)}", flush=True)

    Z = group_zscores(Xtf, codes, len(CATS))              # 6 x n_tf
    # TFs with zero across-state variance (unexpressed, or flat) have undefined
    # z-scores and cannot be assigned a state. Drop them and say how many.
    ok = np.isfinite(Z).all(axis=0)
    dropped = [t for t, k in zip(tf_cols, ok) if not k]
    if dropped:
        print(f"  dropped {len(dropped)} reference TFs with no across-state "
              f"variance: {dropped[:8]}{' ...' if len(dropped) > 8 else ''}", flush=True)
    tf_cols = [t for t, k in zip(tf_cols, ok) if k]
    Xtf, Z = Xtf[:, ok], Z[:, ok]
    print(f"  reference TFs scored: {len(tf_cols)}", flush=True)
    zdf = pd.DataFrame(Z, index=CATS, columns=tf_cols)
    i_tex, i_trm = CATS.index("TEX"), CATS.index("TRM")

    # ---------------------------------------------------- expression_z baseline
    argmax_cat = zdf.idxmax(axis=0)
    calls = pd.DataFrame({
        "tf": tf_cols,
        "state": [TO_STATE[argmax_cat[t]] for t in tf_cols],
        "score": [float(zdf[t].max()) for t in tf_cols],
        "pvalue": np.nan, "log2fc": np.nan,
    })
    contrast = pd.DataFrame({"tf": tf_cols,
                             "score": Z[i_tex] - Z[i_trm]})

    # permutation null: shuffle cell category labels, recompute C1 recall
    print(f"  running {N_PERM} label permutations ...", flush=True)
    nulls = []
    for k in range(N_PERM):
        perm = rng.permutation(codes)
        Zp = group_zscores(Xtf, perm, len(CATS))
        am = argmax_cats(Zp, CATS)
        nulls.append(recall_of({t for t, c in zip(tf_cols, am) if TO_STATE[c] == "tex"}))
    print(f"  null recall mean={np.mean(nulls):.3f} p95={np.percentile(nulls,95):.3f}", flush=True)

    # replication across the 6 development cancer types
    rep_rows = []
    ct = a.obs["cancer_type"].astype(str).values
    types = sorted(set(ct))
    per_type_tex = {}
    for t_ in types:
        m = ct == t_
        if len(set(codes[m])) < len(CATS):
            continue
        Zt = group_zscores(Xtf[m], codes[m], len(CATS))
        am = argmax_cats(Zt, CATS)
        per_type_tex[t_] = {g for g, c in zip(tf_cols, am) if TO_STATE[c] == "tex"}
    ntot = len(per_type_tex)
    for g in tf_cols:
        rep_rows.append({"tf": g, "group_type": "cancer_type",
                         "n_called": sum(g in s for s in per_type_tex.values()),
                         "n_total": ntot})
    replication = pd.DataFrame(rep_rows)

    # shortlist: top 19 by TEX-vs-TRM delta, matching Chung's screen size
    top = contrast.sort_values("score", ascending=False).head(19)
    shortlist = pd.DataFrame({"rank": range(1, len(top) + 1), "tf": top.tf.values,
                              "predicted_direction": "up", "target_state": "tex"})
    write_submission("stage3_baselines/expression_z", calls, contrast, nulls,
                     replication, None, shortlist)

    # ------------------------------------------------------- prior_random floor
    n_call = int((calls.state == "tex").sum())
    rand_tex = set(rng.choice(tf_cols, size=n_call, replace=False))
    rcalls = pd.DataFrame({"tf": tf_cols,
                           "state": ["tex" if t in rand_tex else "other" for t in tf_cols],
                           "score": rng.normal(size=len(tf_cols)),
                           "pvalue": np.nan, "log2fc": np.nan})
    rcontrast = pd.DataFrame({"tf": tf_cols, "score": rng.normal(size=len(tf_cols))})
    # A random caller's null must come from ITS OWN procedure, not another
    # baseline's. Because the procedure ignores labels, its null matches its
    # observed recall, so C2 correctly refuses to certify it.
    rnulls = [recall_of(rng.choice(tf_cols, size=n_call, replace=False))
              for _ in range(N_PERM)]
    write_submission("stage3_baselines/prior_random", rcalls, rcontrast, rnulls)
    print(f"  prior_random: called {n_call}/{len(tf_cols)} TFs tex; "
          f"own null mean={np.mean(rnulls):.3f}", flush=True)

    # -------------------------------------------- marker_prior (CollecTRI, ULM)
    try:
        import decoupler as dc
        net = pd.read_parquet("collectri_human.parquet")
        pseudo = pd.DataFrame(
            {c: np.asarray(a[a.obs.cat == c].X.mean(axis=0)).ravel() for c in CATS},
            index=a.var_names).T
        est = dc.mt.ulm(data=pseudo, net=net, tmin=5, verbose=False)
        act = est[0] if isinstance(est, tuple) else est
        act = act.reindex(CATS)
        za = (act - act.mean()) / act.std().replace(0, np.nan)
        keep = [c for c in za.columns if c in universe_ref]
        za = za[keep]
        am = za.idxmax(axis=0)
        ccalls = pd.DataFrame({"tf": keep,
                               "state": [TO_STATE[am[t]] for t in keep],
                               "score": [float(za[t].max()) for t in keep],
                               "pvalue": np.nan, "log2fc": np.nan})
        ccontrast = pd.DataFrame({"tf": keep,
                                  "score": (za.loc["TEX"] - za.loc["TRM"]).values})
        mnulls = []
        for _ in range(100):
            pc = rng.permutation(a.obs.cat.values)
            pb = pd.DataFrame({c: np.asarray(a[pc == c].X.mean(axis=0)).ravel()
                               for c in CATS}, index=a.var_names).T
            e2 = dc.mt.ulm(data=pb, net=net, tmin=5, verbose=False)
            A2 = (e2[0] if isinstance(e2, tuple) else e2).reindex(CATS)
            Z2 = (A2 - A2.mean()) / A2.std().replace(0, np.nan)
            Z2 = Z2[[c for c in Z2.columns if c in universe_ref]]
            am2 = Z2.apply(lambda col: col.idxmax() if col.notna().any() else None)
            mnulls.append(recall_of({t for t, c in am2.items() if c == "TEX"}))
        write_submission("stage3_baselines/marker_prior", ccalls, ccontrast, mnulls)
        print(f"  marker_prior null mean={np.mean(mnulls):.3f}", flush=True)
        print(f"  marker_prior: {len(keep)} reference TFs with CollecTRI activity", flush=True)
    except Exception as e:
        print(f"  marker_prior SKIPPED: {type(e).__name__}: {e}", flush=True)

    print("\nsubmissions written under stage3_baselines/")


if __name__ == "__main__":
    main()
