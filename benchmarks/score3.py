#!/usr/bin/env python3
"""Stage 3 scorer (version 3.0) - TF and receptor programme discovery.

Scores a submission against the pre-registered criteria in STAGE3_PREREG.md,
using Chung et al. 2026 Supplementary Tables 2-5 as ground truth.

Usage:
    python score3.py SUBMISSION_DIR [--reference chung_tf_reference.csv]
                                    [--collectri collectri_human.parquet]
                                    [--out score3.json]

Submission files (all in SUBMISSION_DIR; missing optional files -> criterion
"not assessed", which scores 0 but is reported distinctly from a failed test).

  REQUIRED
    tf_calls.csv            tf, state, score, pvalue, log2fc
                            One row per TF per state the method calls selective.
                            `state` must be one of STATES below. `score` is the
                            method's continuous selectivity statistic.
    tf_texterm_vs_trm.csv   tf, score   (higher = more TEXterm-like than TRM)
                            The direct contrast; Chung's second-round test.

  OPTIONAL
    null_recalls.json       {"n_permutations": int, "recalls": [float, ...]}
                            C1 recall under >=100 state-label permutations.
    replication.csv         tf, group_type, n_called, n_total
                            group_type in {"cancer_type", "donor"}.
    tf_receptor_edges.csv   tf, receptor, weight, sign
    shortlist.csv           rank, tf, predicted_direction, target_state

Every criterion reports {"value", "assessed", ...}. The composite is the mean of
assessed criteria weighted by WEIGHTS; unassessed criteria contribute 0 but are
listed, so a partial submission can never outscore a complete one by omission.
"""
import argparse, json, os, sys
import numpy as np
import pandas as pd

SCORER_VERSION = "3.0"

# Analysis-state vocabulary for `tf_calls.csv`. Deliberately finer on the
# exhaustion axis than the frozen Stage 2 canonical vocabulary, because the
# TEXterm/TRM contrast is what Chung's result turns on.
STATES = ["naive", "tcm", "tem", "temra", "trm", "tpex",
          "tex_int", "tex_term", "tex", "effector", "proliferating", "mait", "other"]

# States that count as "terminal exhaustion" when matching Chung's TEXterm list.
TEXTERM_STATES = {"tex_term", "tex"}

# Chung called 34 of 695 TFs TEXterm-specific (4.9%). A method labelling more
# than this fraction of its TF universe TEXterm-selective is not making a
# selective claim and forfeits C1.
OVERCALL_LIMIT = 0.40

WEIGHTS = {"C1": 0.25, "C2": 0.15, "C3": 0.20,
           "C4": 0.15, "C5": 0.10, "C6": 0.10, "C7": 0.05}

RECEPTOR_PANEL = [
    "PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "BTLA", "CD160", "CD244", "VSIR",
    "ENTPD1", "NT5E", "CD101", "CD38",
    "TNFRSF9", "TNFRSF18", "TNFRSF4", "ICOS", "CD28",
    "CXCR6", "CX3CR1", "CCR7", "SELL", "S1PR1", "ITGAE", "ITGA1",
    "IL7R", "IL2RB", "IL21R", "IL10RA", "TGFBR2",
]


# ---------------------------------------------------------------- ground truth
def load_reference(path):
    """Ground truth keyed by MOUSE TF.

    Chung's lists are mouse genes. A few map to more than one human symbol
    (e.g. Zfp324 -> ZNF324;ZNF324B). Counting expanded human symbols would
    inflate the 34/20/30 denominators the pre-registration fixes, so each
    mouse TF is one unit and counts as recovered if ANY of its human
    orthologs was called.
    """
    ref = pd.read_csv(path)

    def ortho_map(mask):
        m = {}
        for mouse, v in zip(ref.loc[mask, "tf_mouse"], ref.loc[mask, "tf_human"]):
            hs = {x.strip().upper() for x in str(v).split(";") if x and str(v) != "nan"}
            if hs:
                m[mouse] = hs
        return m

    def human_set(mask):
        out = set()
        for v in ref.loc[mask, "tf_human"].dropna():
            out.update(x.strip().upper() for x in str(v).split(";") if x)
        return out

    gt = {
        "texterm_map": ortho_map(ref.texterm_singletasker.fillna(False).astype(bool)),
        "trm_map": ortho_map(ref.trm_singletasker.fillna(False).astype(bool)),
        "texterm": human_set(ref.texterm_singletasker.fillna(False).astype(bool)),
        "trm": human_set(ref.trm_singletasker.fillna(False).astype(bool)),
        "multitasker": human_set(ref.texterm_trm_multitasker.fillna(False).astype(bool)),
        "perturbseq": human_set(ref.perturbseq_cl13.fillna(False).astype(bool)),
        "all": human_set(pd.Series(True, index=ref.index)),
    }
    # ZSCAN20 has no known binding motif; it stays in the denominator on purpose
    # (prereg section 7), so the ceiling for a motif-based method is 33/34.
    gt["motif_blind"] = {"ZSCAN20"} & gt["texterm"]
    return ref, gt


def read_csv(d, name, required_cols):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        return None, f"{name} absent"
    df = pd.read_csv(p)
    miss = [c for c in required_cols if c not in df.columns]
    if miss:
        return None, f"{name} missing columns {miss}"
    return df, None


def expand_tfs(series):
    return {str(x).strip().upper() for x in series.dropna() if str(x).strip()}


def auroc(pos_scores, neg_scores):
    """Mann-Whitney U based AUROC; ties contribute 0.5."""
    pos, neg = np.asarray(pos_scores, float), np.asarray(neg_scores, float)
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    allv = np.concatenate([pos, neg])
    ranks = pd.Series(allv).rank().to_numpy()
    rp = ranks[: len(pos)].sum()
    return float((rp - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def boot_ci(hits, n, iters=2000, seed=0):
    if n == 0:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    v = np.zeros(n, float)
    v[:hits] = 1.0
    draws = rng.choice(v, size=(iters, n), replace=True).mean(axis=1)
    return (float(np.percentile(draws, 2.5)), float(np.percentile(draws, 97.5)))


# ------------------------------------------------------------------- criteria
def score(subdir, ref_path, collectri_path=None):
    ref, gt = load_reference(ref_path)
    C, notes = {}, []

    calls, err_calls = read_csv(subdir, "tf_calls.csv",
                                ["tf", "state", "score"])
    contrast, err_contr = read_csv(subdir, "tf_texterm_vs_trm.csv", ["tf", "score"])
    if err_calls:
        notes.append(err_calls)
    if err_contr:
        notes.append(err_contr)

    # ---- C1 conservation recovery -------------------------------------------
    if calls is not None:
        bad = sorted(set(calls.state.astype(str)) - set(STATES))
        if bad:
            notes.append(f"tf_calls.csv has non-vocabulary states {bad[:5]}")
        tex_called = expand_tfs(calls.loc[calls.state.astype(str).isin(TEXTERM_STATES), "tf"])
        universe = expand_tfs(calls.tf)
        tmap = gt["texterm_map"]                       # mouse TF -> {human orthologs}
        hits = sorted(m for m, hs in tmap.items() if hs & tex_called)
        denom = len(tmap)                              # 34 mouse TFs, per prereg
        recall = len(hits) / denom if denom else 0.0
        lo, hi = boot_ci(len(hits), denom)
        frac_called = len(tex_called) / len(universe) if universe else 0.0
        C["C1"] = {"value": recall, "assessed": True,
                   "n_recovered": len(hits), "n_denominator": denom,
                   "ci95": [lo, hi], "recovered": hits,
                   "missed": sorted(m for m in tmap if m not in set(hits)),
                   "n_called_texterm": len(tex_called),
                   "tf_universe_size": len(universe),
                   "fraction_of_universe_called": round(frac_called, 4),
                   "precision": round(len(hits) / len(tex_called), 4) if tex_called else 0.0,
                   "motif_blind_in_denominator": sorted(gt["motif_blind"])}
        # Chung's own published figures (19/34 by activity, 24/34 by expression)
        # come from the PAIRWISE TEX-vs-TRM comparison, not from an argmax over
        # all states, so they are not directly comparable to the C1 value above.
        # Report the pairwise statistic separately, unweighted, so the two are
        # never conflated.
        if contrast is not None:
            cs = (contrast.assign(tf=contrast.tf.astype(str).str.strip().str.upper())
                          .groupby("tf")["score"].max())
            gt_cnt = sum(1 for hs in tmap.values()
                         if any(h in cs.index and cs[h] > 0 for h in hs))
            C["C1"]["chung_pairwise"] = {
                "n_tex_gt_trm": gt_cnt, "n_denominator": denom,
                "value": round(gt_cnt / denom, 4) if denom else None,
                "chung_published_expression": "24/34",
                "chung_published_activity": "19/34",
                "note": "diagnostic only; not part of the composite"}
        # A selectivity claim must be selective. Chung called 34 of 695 TFs
        # TEXterm-specific (4.9%). Recall is trivially inflated by calling most
        # of the universe, so an over-caller forfeits C1.
        if frac_called > OVERCALL_LIMIT:
            C["C1"]["value"] = 0.0
            C["C1"]["voided_by_overcalling"] = True
            C["C1"]["overcall_limit"] = OVERCALL_LIMIT
    else:
        C["C1"] = {"value": 0.0, "assessed": False, "reason": err_calls}

    # ---- C2 permutation null -------------------------------------------------
    npath = os.path.join(subdir, "null_recalls.json")
    if os.path.exists(npath) and C["C1"]["assessed"]:
        nj = json.load(open(npath))
        rec = np.asarray(nj.get("recalls", []), float)
        nperm = int(nj.get("n_permutations", len(rec)))
        if len(rec) < 100:
            C["C2"] = {"value": 0.0, "assessed": True, "n_permutations": len(rec),
                       "reason": "fewer than 100 permutations"}
        else:
            obs = C["C1"]["value"]
            p_emp = float((np.sum(rec >= obs) + 1) / (len(rec) + 1))
            sep = float(obs - np.percentile(rec, 95))
            C["C2"] = {"value": 1.0 if p_emp < 0.05 else 0.0, "assessed": True,
                       "p_empirical": p_emp, "null_mean": float(rec.mean()),
                       "null_p95": float(np.percentile(rec, 95)),
                       "separation_above_null_p95": sep, "n_permutations": nperm}
            # Prereg: C1 is void if it is not separated from its own null.
            if p_emp >= 0.05:
                C["C1"]["value"] = 0.0
                C["C1"]["voided_by_C2"] = True
    else:
        C["C2"] = {"value": 0.0, "assessed": False,
                   "reason": "null_recalls.json absent" if not os.path.exists(npath)
                             else "C1 not assessed"}

    # ---- C3 TEXterm vs TRM discrimination ------------------------------------
    if contrast is not None:
        s = (contrast.assign(tf=contrast.tf.astype(str).str.strip().str.upper())
                     .groupby("tf")["score"].max())
        def per_mouse(mp):
            out = {}
            for mouse, hs in mp.items():
                v = [s[h] for h in hs if h in s.index]
                if v:
                    out[mouse] = max(v)
            return pd.Series(out, dtype=float)
        pos = per_mouse(gt["texterm_map"])
        neg = per_mouse(gt["trm_map"])
        a = auroc(pos.values, neg.values)
        C["C3"] = {"value": float(a) if np.isfinite(a) else 0.0, "assessed": True,
                   "n_texterm_scored": int(len(pos)), "n_texterm_total": len(gt["texterm_map"]),
                   "n_trm_scored": int(len(neg)), "n_trm_total": len(gt["trm_map"])}
        if len(pos) < 10 or len(neg) < 6:
            C["C3"]["warning"] = "fewer than half of either reference set was scored"
    else:
        C["C3"] = {"value": 0.0, "assessed": False, "reason": err_contr}

    # ---- C4 cross-cancer replication / C5 donor robustness -------------------
    rep, err_rep = read_csv(subdir, "replication.csv",
                            ["tf", "group_type", "n_called", "n_total"])
    for code, gtype in (("C4", "cancer_type"), ("C5", "donor")):
        if rep is None:
            C[code] = {"value": 0.0, "assessed": False, "reason": err_rep}
            continue
        sub = rep[rep.group_type.astype(str) == gtype]
        if sub.empty:
            C[code] = {"value": 0.0, "assessed": False,
                       "reason": f"no rows with group_type={gtype}"}
            continue
        frac = (sub.n_called / sub.n_total.replace(0, np.nan))
        replicated = (frac > 0.5)
        C[code] = {"value": float(replicated.mean()), "assessed": True,
                   "n_tfs": int(len(sub)), "n_replicating": int(replicated.sum()),
                   "median_fraction_of_groups": float(frac.median()),
                   "rule": "a TF replicates if called in >50% of groups"}

    # ---- C6 TF -> receptor edges ---------------------------------------------
    edges, err_edges = read_csv(subdir, "tf_receptor_edges.csv",
                                ["tf", "receptor", "weight"])
    if edges is None:
        C["C6"] = {"value": 0.0, "assessed": False, "reason": err_edges}
    else:
        e = edges.assign(tf=edges.tf.astype(str).str.upper(),
                         receptor=edges.receptor.astype(str).str.upper())
        off = sorted(set(e.receptor) - set(RECEPTOR_PANEL))
        e = e[e.receptor.isin(RECEPTOR_PANEL)]
        entry = {"n_edges": int(len(e)),
                 "n_receptors_covered": int(e.receptor.nunique()),
                 "n_receptors_in_panel": len(RECEPTOR_PANEL),
                 "off_panel_receptors_ignored": off[:10]}
        if collectri_path and os.path.exists(collectri_path) and len(e):
            net = pd.read_parquet(collectri_path)
            prior = {(str(a).upper(), str(b).upper())
                     for a, b in zip(net.source, net.target)}
            prior_tfs = {str(a).upper() for a in net.source}
            # Only TFs that CollecTRI knows about can be credited or penalised.
            ev = e[e.tf.isin(prior_tfs)]
            hit = [(t, r) in prior for t, r in zip(ev.tf, ev.receptor)]
            prec = float(np.mean(hit)) if len(hit) else np.nan
            # Background: density of prior edges over the same TF x panel grid.
            bg = np.mean([(t, r) in prior
                          for t in sorted(set(ev.tf)) for r in RECEPTOR_PANEL]) \
                 if len(ev) else np.nan
            entry.update({"precision_vs_collectri": prec,
                          "background_density": float(bg) if np.isfinite(bg) else None,
                          "n_edges_with_known_tf": int(len(ev)),
                          "enrichment_over_background":
                              float(prec / bg) if (np.isfinite(prec) and np.isfinite(bg) and bg > 0) else None})
            # Score is enrichment over background, capped at 1.0 at 3x.
            val = 0.0 if not np.isfinite(prec) or not np.isfinite(bg) or bg <= 0 \
                  else min(1.0, (prec / bg) / 3.0)
        else:
            entry["note"] = "CollecTRI not supplied; scored on panel coverage only"
            val = min(1.0, entry["n_receptors_covered"] / len(RECEPTOR_PANEL))
        entry.update({"value": val, "assessed": True})
        C["C6"] = entry

    # ---- C7 actionable shortlist ---------------------------------------------
    sl, err_sl = read_csv(subdir, "shortlist.csv",
                          ["rank", "tf", "predicted_direction", "target_state"])
    if sl is None:
        C["C7"] = {"value": 0.0, "assessed": False, "reason": err_sl}
    else:
        n = len(sl)
        dirs_ok = set(sl.predicted_direction.astype(str).str.lower()) <= {"up", "down",
                                                                          "activating", "repressing"}
        # Chung screened 19 TFs with 4 guides each; 10-30 is actionable.
        size_ok = 10 <= n <= 30
        novel = expand_tfs(sl.tf) - gt["all"]
        C["C7"] = {"value": float(0.5 * size_ok + 0.5 * dirs_ok), "assessed": True,
                   "n_shortlist": n, "size_actionable": bool(size_ok),
                   "directions_valid": bool(dirs_ok),
                   "n_not_in_chung_reference": len(novel),
                   "novel_candidates": sorted(novel)[:30],
                   "rule": "actionable = 10-30 TFs with a valid predicted direction"}

    composite = sum(WEIGHTS[k] * C[k]["value"] for k in WEIGHTS)
    return {"scorer_version": SCORER_VERSION,
            "composite": round(float(composite), 4),
            "weights": WEIGHTS,
            "criteria": C,
            "n_assessed": sum(1 for k in WEIGHTS if C[k]["assessed"]),
            "notes": notes}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("submission_dir")
    ap.add_argument("--reference", default="chung_tf_reference.csv")
    ap.add_argument("--collectri", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if not os.path.isdir(a.submission_dir):
        sys.exit(f"no such directory: {a.submission_dir}")
    res = score(a.submission_dir, a.reference, a.collectri)
    txt = json.dumps(res, indent=2)
    if a.out:
        open(a.out, "w").write(txt)
    print(txt)


if __name__ == "__main__":
    main()
