#!/usr/bin/env python3
"""Frozen Stage-2 scorer. Reads a method's predictions and the SEALED truth table; writes score.json.

  python benchmarks/score.py --pred <files_dir>/predictions --data $TCELL_DATA --out score.json

Benchmark v2 (2 Dec 2026): evaluation inputs cha_mix(+_d50/_d25) and zhang_mix replace v1's class-pure cha_ts, cha_tmem,
zhang_mem, zhang_tcm (see build_eval_sets.py and CALIBRATION.md); truth in _sealed/truth_v2.csv.gz. "cha_mix(ts)" below
means the 16,599 tumour-specific cells of cha_mix; its 2,856 memory negatives enter only C4 and the floors.
Pre-registered before any campaign method ran (sha256 of this file is stamped into the campaign at init):
  C1 accuracy        mean macro-F1 over canonical states, zheng_val and cha_mix(ts) (scored cells only)
  C2 generalisation  worst macro-F1 over held-out groups: each zheng_val cancer type with >= 500 scored cells, and cha_mix(ts)
  C3 bio-conservation bio * (0.5 + 0.5 * mixing): bio = chance-corrected kNN label purity, mixing = normalised kNN batch
                     entropy (k = 15) on the method's embedding of januszyk_heldout (batch = study) and cha_all (batch =
                     chemistry); mean of sets. Mixing earns credit only alongside preserved biology (a random embedding
                     mixes perfectly and scores 0).
  C4 Tpex vs memory  0.4 * rescaled AUC(Tex vs Tpex, cha_mix(ts)) + 0.3 * max(0, Tpex recall - memory->Tpex rate) for
                     pool A (memory negatives inside zhang_mix) + 0.3 * the same for pool B (memory negatives inside
                     cha_mix: same samples and chemistry as the Tpex cells); Tpex recall on the tpex cells of cha_mix(ts)
  C5 rare/uncertainty 0.5 * mean recall of rare canonical states (< 5% prevalence, >= 20 cells) + 0.5 * max(0, Brier
                     skill score vs the frozen development prior in canonical_prior.csv); a prior-only predictor scores 0
  C6 depth/platform  retained SKILL, skill = max(0, (metric - chance) / (1 - chance)), chance measured on the seeded
                     prior-random floor (CHANCE_F1); 0.75 * mean retained skill (d50, d25 vs full; macro-F1 on zheng_val,
                     macro-F1 and rescaled AUC on cha_mix(ts)) + 0.25 * retained skill on Smart-seq2; a component whose
                     full-depth skill is < 0.05 counts 0 (robustly useless is not robust)
  C7 compute         cost * mean(C1..C6), cost = 0.5 * min(1, 1800 s / wall) + 0.5 * min(1, 16 GB / peak RSS), from
                     run_record.json; efficiency only counts for a method that does something
  composite          0.20 C1 + 0.15 C2 + 0.10 C3 + 0.25 C4 + 0.10 C5 + 0.10 C6 + 0.10 C7 (only if all 7 assessed)
  floors             in pool A AND pool B: memory->Tpex false-call rate <= 0.25 AND Tpex recall - memory->Tpex rate
                     >= 0.10 (separation: a method must call author Tpex cells Tpex clearly more often than memory cells;
                     never calling Tpex, or calling it at random, gives 0 and fails)
"""
import argparse, hashlib, json, math, os, sys
import numpy as np, pandas as pd

SCORER_VERSION = "2.0"
CANON = ["naive", "memory", "effector", "trm", "tpex", "tex", "isg", "proliferating", "mait", "other"]
WEIGHTS = {"C1": .20, "C2": .15, "C3": .10, "C4": .25, "C5": .10, "C6": .10, "C7": .10}
FLOOR_FALSE_TPEX = 0.25
FLOOR_SEPARATION = 0.10
SEED = 20261207
TRUTH_FILE = "truth_v2.csv.gz"
SCORED_ROLES = ("eval", "ts")      # rows scored for C1/C2/C5/C6; neg_B / neg_A / pool_C / distractor feed C4 only
SCORER_VERSION_NOTE = ("v2.0: mixture evaluation inputs and a separation floor (CALIBRATION.md, benchmark v2); "
                       "calibrated on the 3 baselines before any campaign method ran on v2")
CHANCE_F1 = {"zheng_val": 0.11, "cha_mix": 0.0574, "zheng_chol_ss2": 0.1294}   # measured on prior_random v2, seed 20261207
MIN_SKILL = 0.05


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def load_pred(pdir, set_id, ids):
    for ext in (".parquet", ".csv.gz", ".csv"):
        p = os.path.join(pdir, set_id + ext)
        if os.path.exists(p):
            df = pd.read_parquet(p) if ext == ".parquet" else pd.read_csv(p)
            break
    else:
        return None, "no prediction file"
    if "cell_id" not in df:
        return None, "no cell_id column"
    df = df.drop_duplicates("cell_id").set_index("cell_id")
    missing = len(set(ids) - set(df.index))
    if missing:
        return None, "%d of %d cells missing" % (missing, len(ids))
    df = df.loc[ids]
    if "state" in df:
        bad = sorted(set(df["state"].astype(str)) - set(CANON))
        if bad:
            return None, "non-canonical states %s" % bad[:5]
    pc = [c for c in df.columns if c.startswith("p_")]
    if pc:
        unk = [c for c in pc if c[2:] not in CANON]
        if unk:
            return None, "unknown probability columns %s" % unk
        s = df[pc].sum(1).values
        if not np.allclose(s, 1, atol=1e-3):
            return None, "probabilities do not sum to 1"
    if "tex_score" in df and not np.isfinite(df["tex_score"].astype(float)).all():
        return None, "tex_score has non-finite values"
    return df, None


def discrete(df):
    if df is None:
        return None
    if "state" in df:
        return df["state"].astype(str).values
    pc = [c for c in df.columns if c.startswith("p_")]
    if pc:
        return np.array([c[2:] for c in pc])[df[pc].values.argmax(1)]
    return None


def tex_rank(df):
    if df is None:
        return None
    if "tex_score" in df:
        return df["tex_score"].astype(float).values
    if "p_tex" in df and "p_tpex" in df:
        return (df["p_tex"] - df["p_tpex"]).astype(float).values
    st = discrete(df)
    if st is not None:
        return np.where(st == "tex", 1.0, np.where(st == "tpex", 0.0, 0.5))
    return None


def macro_f1(y, yhat, min_n=20):
    labs = [l for l in np.unique(y) if (y == l).sum() >= min_n]
    f = []
    for l in labs:
        tp = np.sum((y == l) & (yhat == l)); fp = np.sum((y != l) & (yhat == l)); fn = np.sum((y == l) & (yhat != l))
        f.append(0.0 if tp == 0 else 2 * tp / (2 * tp + fp + fn))
    return float(np.mean(f)) if f else float("nan")


def auc(pos, neg):
    s = np.concatenate([pos, neg]); r = pd.Series(s).rank().values
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def knn_c3(emb, bio, batch, k=15, n=20000):
    # Exact, library-independent kNN: elementwise squared distances (no BLAS) in float64 and a STABLE sort, so ties
    # (common for low-dimensional score embeddings) break by cell order identically on every machine and library
    # version. (sklearn's NearestNeighbors gave different C3 values across versions because of tie order.)
    rng = np.random.default_rng(SEED); idx = np.arange(len(bio))
    if len(idx) > n:
        idx = np.sort(rng.choice(idx, n, replace=False))
    X = np.asarray(emb, dtype=np.float64)[idx]; b, ba = np.asarray(bio)[idx], np.asarray(batch)[idx]
    nb = np.empty((len(X), k), dtype=np.int64); step = max(1, int(2e7 // max(1, len(X) * X.shape[1])))
    for i in range(0, len(X), step):
        d = ((X[i:i + step, None, :] - X[None, :, :]) ** 2).sum(-1)
        for r in range(d.shape[0]):
            d[r, i + r] = np.inf                       # exclude self
        nb[i:i + step] = np.argsort(d, axis=1, kind="stable")[:, :k]
    purity = (b[nb] == b[:, None]).mean()
    pr = pd.Series(b).value_counts(normalize=True).values; exp = float((pr ** 2).sum())
    bio_s = max(0.0, (purity - exp) / (1 - exp)) if exp < 1 else float("nan")
    gp = pd.Series(ba).value_counts(normalize=True); hg = -(gp * np.log(gp)).sum()
    codes = pd.Categorical(ba).codes; nbc = codes[nb]; H = []
    for row in nbc:
        c = np.bincount(row) / len(row); c = c[c > 0]; H.append(-(c * np.log(c)).sum())
    mix = float(min(1.0, np.mean(H) / hg)) if hg > 0 else float("nan")
    return bio_s * (0.5 + 0.5 * mix), {"bio_purity_chance_corrected": round(bio_s, 4), "batch_mixing": round(mix, 4), "cells": int(len(idx))}


def ece(prob_max, correct, bins=15):
    e, edges = 0.0, np.linspace(0, 1, bins + 1)
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (prob_max > lo) & (prob_max <= hi)
        if m.any():
            e += m.mean() * abs(correct[m].mean() - prob_max[m].mean())
    return float(e)


def score(pred_dir, data):
    T = pd.read_csv(os.path.join(data, "benchmarks", "_sealed", TRUTH_FILE), low_memory=False)
    sets = {s: g.reset_index(drop=True) for s, g in T.groupby("set_id")}
    P, cover = {}, {}
    for s, g in sets.items():
        df, err = load_pred(pred_dir, s, g.cell_id.tolist())
        P[s] = df; cover[s] = "ok" if df is not None else err
    res = {"scorer_version": SCORER_VERSION, "note": SCORER_VERSION_NOTE, "scorer_sha256": sha256(os.path.abspath(__file__)),
           "truth_sha256": sha256(os.path.join(data, "benchmarks", "_sealed", TRUTH_FILE)),
           "coverage": cover, "criteria": {}, "floors": {}}
    C = res["criteria"]

    def scored(s):
        g = sets[s]; m = ((g.truth_canonical != "UNSCORED") & g.role.isin(SCORED_ROLES)).values
        return g, m

    # C1, C2
    f1 = {}
    for s in ("zheng_val", "cha_mix"):
        st = discrete(P[s])
        if st is not None:
            g, m = scored(s); f1[s] = macro_f1(g.truth_canonical.values[m], st[m])
    if len(f1) == 2:
        C["C1"] = {"value": float(np.mean(list(f1.values()))), "assessed": True, "macro_f1": f1}
        grp = {}
        st = discrete(P["zheng_val"]); g, m = scored("zheng_val")
        for ct in sorted(g.cancer_type.unique()):
            mm = m & (g.cancer_type.values == ct)
            if mm.sum() >= 500:
                grp["zheng_val:" + ct] = macro_f1(g.truth_canonical.values[mm], st[mm])
        grp["cha_mix(ts)"] = f1["cha_mix"]
        C["C2"] = {"value": float(np.nanmin(list(grp.values()))), "assessed": True, "by_group": grp}
    else:
        C["C1"] = C["C2"] = {"value": None, "assessed": False, "why": "needs state or p_* on zheng_val and cha_mix"}

    # C3
    c3, det = [], {}
    for s in ("januszyk_heldout", "cha_all"):
        p = os.path.join(pred_dir, s + "_embedding.npy")
        if os.path.exists(p):
            emb = np.load(p); g = sets[s]
            if emb.shape[0] != len(g):
                det[s] = "embedding rows %d != cells %d" % (emb.shape[0], len(g)); continue
            v, d = knn_c3(emb, g.truth_raw.values, g.batch.values); c3.append(v); det[s] = d
    C["C3"] = ({"value": float(np.mean(c3)), "assessed": True, "by_set": det} if len(c3) == 2
               else {"value": None, "assessed": False, "why": "needs <set>_embedding.npy for januszyk_heldout and cha_all", "by_set": det})

    # C4
    g = sets["cha_mix"]; gz = sets["zhang_mix"]; role = g.role.values; tc = g.truth_canonical.values
    ts = role == "ts"; tp = ts & (tc == "tpex"); tx = ts & (tc == "tex"); negb = role == "neg_B"
    nega = gz.role.values == "neg_A"; poolc = gz.role.values == "pool_C"
    r = tex_rank(P["cha_mix"])
    c4 = {}
    if r is not None:
        a = auc(r[tx], r[tp])
        c4["auc_tex_vs_tpex"] = a; c4["auc_rescaled"] = max(0.0, (a - 0.5) / 0.5)
    st_c, st_z = discrete(P["cha_mix"]), discrete(P["zhang_mix"])
    if st_c is not None and st_z is not None:
        rec = float((st_c[tp] == "tpex").mean())
        c4["tpex_recall"] = rec; c4["tex_called_tpex"] = float((st_c[tx] == "tpex").mean())
        c4["memory_called_tpex_A"] = float((st_z[nega] == "tpex").mean())
        c4["memory_called_tpex_B"] = float((st_c[negb] == "tpex").mean())
        c4["separation_A"] = rec - c4["memory_called_tpex_A"]; c4["separation_B"] = rec - c4["memory_called_tpex_B"]
        c4["pool_C_tcm_called_tpex"] = float((st_z[poolc] == "tpex").mean())
    if "auc_rescaled" in c4 and "tpex_recall" in c4:
        v = 0.4 * c4["auc_rescaled"] + 0.3 * max(0, c4["separation_A"]) + 0.3 * max(0, c4["separation_B"])
        C["C4"] = {"value": float(v), "assessed": True, **{k: round(x, 4) for k, x in c4.items()}}
        res["floors"] = {"memory_called_tpex_A<=0.25": c4["memory_called_tpex_A"] <= FLOOR_FALSE_TPEX,
                         "memory_called_tpex_B<=0.25": c4["memory_called_tpex_B"] <= FLOOR_FALSE_TPEX,
                         "separation_A>=0.10": c4["separation_A"] >= FLOOR_SEPARATION,
                         "separation_B>=0.10": c4["separation_B"] >= FLOOR_SEPARATION}
    else:
        C["C4"] = {"value": None, "assessed": False, "why": "needs a tex ranking and discrete calls on cha_mix and zhang_mix", **c4}

    # C5
    prior = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "canonical_prior.csv"), index_col=0)["prior"].reindex(CANON).values
    rec, bs_m, bs_p = [], [], []
    for s in ("zheng_val", "cha_mix"):
        st = discrete(P[s])
        if st is None:
            continue
        g, m = scored(s); y = g.truth_canonical.values[m]; yh = st[m]
        prev = pd.Series(y).value_counts(normalize=True)
        for l, pv in prev.items():
            if pv < 0.05 and (y == l).sum() >= 20:
                rec.append(float((yh[y == l] == l).mean()))
        pc = ["p_" + c for c in CANON]
        if all(c in P[s].columns for c in pc):
            pm = P[s][pc].values[m]; Y = (np.array(CANON)[None, :] == y[:, None]).astype(float)
            bs_m.append(((pm - Y) ** 2).sum(1)); bs_p.append(((prior[None, :] - Y) ** 2).sum(1))
    if rec and len(bs_m) == 2:
        bss = 1 - np.concatenate(bs_m).mean() / np.concatenate(bs_p).mean()
        C["C5"] = {"value": 0.5 * float(np.mean(rec)) + 0.5 * max(0.0, float(bss)), "assessed": True,
                   "rare_recall": float(np.mean(rec)), "brier_skill_vs_prior": float(bss)}
    else:
        C["C5"] = {"value": None, "assessed": False, "why": "needs all ten p_<state> columns on zheng_val and cha_mix",
                   "rare_recall": float(np.mean(rec)) if rec else None}

    # C6
    def skill(v, c):
        return max(0.0, (v - c) / (1 - c))
    def m_f1(s):
        st = discrete(P.get(s))
        if st is None: return None
        g, m = scored(s); base = s.split("_d")[0] if s.startswith("cha_mix_d") or s.startswith("zheng_val_d") else s
        return skill(macro_f1(g.truth_canonical.values[m], st[m]), CHANCE_F1[base])
    def m_auc(s):
        rr = tex_rank(P.get(s))
        if rr is None: return None
        g = sets[s]; ok = g.role.isin(SCORED_ROLES).values; tcv = g.truth_canonical.values
        return max(0.0, (auc(rr[ok & (tcv == "tex")], rr[ok & (tcv == "tpex")]) - .5) / .5)
    rat = []
    for base, fn in (("zheng_val", m_f1), ("cha_mix", m_f1), ("cha_mix", m_auc)):
        full = fn(base)
        for d in ("_d50", "_d25"):
            v = fn(base + d)
            if full is not None and v is not None:
                rat.append(min(1.0, v / full) if full >= MIN_SKILL else 0.0)
    plat = None
    fz, fc = m_f1("zheng_val"), m_f1("zheng_chol_ss2")
    if fz is not None and fc is not None:
        plat = min(1.0, fc / fz) if fz >= MIN_SKILL else 0.0
    C["C6"] = ({"value": 0.75 * float(np.mean(rat)) + 0.25 * plat, "assessed": True, "depth_retained_skill": float(np.mean(rat)),
                "platform_retained_skill": plat}
               if len(rat) == 6 and plat is not None else {"value": None, "assessed": False, "why": "needs predictions on all depth and platform sets"})

    # C7
    rr = os.path.join(pred_dir, "run_record.json")
    if os.path.exists(rr):
        rec7 = json.load(open(rr))
        if rec7.get("exit_code", 1) == 0 and rec7.get("wall_seconds"):
            cost = 0.5 * min(1, 1800 / max(rec7["wall_seconds"], 1)) + 0.5 * min(1, 16 / max(rec7.get("peak_rss_gb") or 16, 1e-3))
            prev = [C[k]["value"] for k in ("C1", "C2", "C3", "C4", "C5", "C6")]
            if all(v is not None for v in prev):
                C["C7"] = {"value": cost * float(np.mean(prev)), "assessed": True, "cost_score": cost,
                           "wall_seconds": rec7["wall_seconds"], "peak_rss_gb": rec7.get("peak_rss_gb")}
    C.setdefault("C7", {"value": None, "assessed": False, "why": "needs run_record.json from benchmarks/run_method.py and C1-C6 assessed"})

    done = [k for k in WEIGHTS if C[k]["assessed"]]
    res["complete"] = len(done) == len(WEIGHTS)
    res["composite"] = float(sum(WEIGHTS[k] * C[k]["value"] for k in WEIGHTS)) if res["complete"] else None
    res["partial_composite"] = (float(sum(WEIGHTS[k] * C[k]["value"] for k in done) / sum(WEIGHTS[k] for k in done)) if done else None)
    res["criteria_assessed"] = done
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--pred", required=True)
    ap.add_argument("--data", default=os.environ.get("TCELL_DATA")); ap.add_argument("--out")
    a = ap.parse_args(); r = score(a.pred, a.data)
    s = json.dumps(r, indent=1, default=float)
    if a.out:
        open(a.out, "w").write(s)
    print(s)
