"""Build the frozen, label-free evaluation inputs and the sealed truth table for benchmarks/score.py.

Inputs : staged benchmark h5ads ($TCELL_DATA/benchmarks/<acc>/...), memory_dilution_pools.csv, the Januszyk CD8
         intermediate tier, canonical_maps.csv.
Outputs: $TCELL_DATA/benchmarks/eval/<set_id>.h5ad   raw counts; obs = cell_id (anonymised, rows shuffled),
                                                     donor_id, sample_id, cancer_type, tissue, batch
         $TCELL_DATA/benchmarks/_sealed/truth.csv.gz  set_id, cell_id, truth_raw, truth_canonical, donor_id,
                                                     cancer_type, batch, pool flags   (read ONLY by score.py)
         $TCELL_DATA/benchmarks/eval/eval_manifest.csv
Depth copies (_d50, _d25) are binomial thinnings of the integer counts. Seed 20261207 throughout.
Usage: python benchmarks/build_eval_sets.py --data $TCELL_DATA"""
import argparse, hashlib, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
ap = argparse.ArgumentParser(); ap.add_argument("--data", default=os.environ.get("TCELL_DATA")); ap.add_argument("--out")
a = ap.parse_args(); D = a.data; OUT = a.out or D
SEED = 20261207; HERE = os.path.dirname(os.path.abspath(__file__))
cmap = pd.read_csv(os.path.join(HERE, "canonical_maps.csv"))
pools = pd.read_csv(os.path.join(D, "benchmarks", "memory_dilution_pools.csv"))
def canon(dataset, col, labels):
    m = cmap[(cmap.dataset == dataset) & (cmap.label_column == col)].set_index("author_label").canonical
    return labels.map(m).fillna("UNSCORED")
def load(rel): return ad.read_h5ad(os.path.join(D, "benchmarks", rel))
rng = np.random.default_rng(SEED)
os.makedirs(os.path.join(OUT, "benchmarks", "eval"), exist_ok=True); os.makedirs(os.path.join(OUT, "benchmarks", "_sealed"), exist_ok=True)
truth, manifest = [], []

def emit(set_id, A, raw, canonical, batch, extra=None, criteria=""):
    n = A.n_obs; order = rng.permutation(n)
    ids = np.array(["%s_%06d" % (set_id, i) for i in range(n)])
    X = A.X[order]; X = sp.csr_matrix(X).astype(np.float32)
    obs = pd.DataFrame({"donor_id": A.obs["donor_id"].astype(str).values[order],
                        "sample_id": A.obs["sample_id"].astype(str).values[order],
                        "cancer_type": A.obs["cancer_type"].astype(str).values[order],
                        "tissue": A.obs["tissue"].astype(str).values[order] if "tissue" in A.obs else "NA",
                        "batch": np.asarray(batch)[order]}, index=ids)
    E = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=A.var_names.astype(str)))
    E.uns["set_id"] = set_id; E.uns["note"] = "label-free evaluation input; counts are raw integers stored as float32"
    p = os.path.join(OUT, "benchmarks", "eval", set_id + ".h5ad"); E.write_h5ad(p, compression="gzip")
    t = pd.DataFrame({"set_id": set_id, "cell_id": ids, "original_id": A.obs_names.astype(str).values[order],
                      "dataset": A.obs["dataset"].astype(str).values[order],
                      "truth_raw": np.asarray(raw)[order], "truth_canonical": np.asarray(canonical)[order],
                      "donor_id": obs.donor_id.values, "cancer_type": obs.cancer_type.values, "batch": obs.batch.values})
    for k, v in (extra or {}).items(): t[k] = np.asarray(v)[order]
    truth.append(t); manifest.append({"set_id": set_id, "cells": n, "genes": E.n_vars, "criteria": criteria, "file": "eval/%s.h5ad" % set_id})
    print(set_id, E.shape, flush=True)
    return E, order

def thin(A, p, seed):
    r = np.random.default_rng(seed); X = sp.csr_matrix(A.X).copy()
    X.data = r.binomial(X.data.astype(np.int64), p).astype(np.float32); X.eliminate_zeros()
    B = A.copy(); B.X = X; return B

# Zheng 2021 validation cancers (+ depth copies) and CHOL Smart-seq2
z = load("GSE156728/GSE156728_CD8T_validation.h5ad"); zl = z.obs["meta.cluster"].astype(str)
emit("zheng_val", z, zl, canon("GSE156728", "meta.cluster", zl), z.obs.donor_id.astype(str), criteria="C1 C2 C5 C6")
for p, tag in ((0.5, "d50"), (0.25, "d25")):
    emit("zheng_val_" + tag, thin(z, p, SEED + int(p * 100)), zl, canon("GSE156728", "meta.cluster", zl), z.obs.donor_id.astype(str), criteria="C6")
zc = load("GSE156728/GSE156728_CD8T_validation_CHOL_SmartSeq2.h5ad"); zcl = zc.obs["meta.cluster"].astype(str)
emit("zheng_chol_ss2", zc, zcl, canon("GSE156728", "meta.cluster", zcl), zc.obs.donor_id.astype(str), criteria="C6 (platform)")
del z

# GSE286827 tumour-specific (Tpex/Tex truth), depth copies, pool-B membership
c = load("GSE286827/GSE286827_TumorSpecific_CD8T.h5ad"); cl = c.obs["tpex_subcluster"].astype(str)
pb = set(pools.loc[pools.pool == "B_within_cohort_50pct", "cell_id"].astype(str))
emit("cha_ts", c, cl, canon("GSE286827", "tpex_subcluster", cl), c.obs.donor_id.astype(str),
     extra={"in_pool_B": c.obs_names.astype(str).isin(pb)}, criteria="C1 C2 C4 C5 C6")
for p, tag in ((0.5, "d50"), (0.25, "d25")):
    emit("cha_ts_" + tag, thin(c, p, SEED + 1 + int(p * 100)), cl, canon("GSE286827", "tpex_subcluster", cl), c.obs.donor_id.astype(str), criteria="C6")
del c
# GSE286827 all CD8: pool-B memory negatives (non-tumour-specific Tmem) and the C3 chemistry-batch set
ca = load("GSE286827/GSE286827_CD8T_all.h5ad")
neg_b = pools[(pools.pool == "B_within_cohort_50pct") & (pools.truth_class == "memory_negative")].cell_id.astype(str)
m = ca[ca.obs_names.astype(str).isin(set(neg_b))].copy(); assert m.n_obs == len(neg_b), (m.n_obs, len(neg_b))
emit("cha_tmem", m, m.obs["cd8t_subcluster"].astype(str), np.repeat("memory", m.n_obs), m.obs.donor_id.astype(str), criteria="C4 (pool B negatives)")
cal = ca.obs["cd8t_subcluster"].astype(str)
emit("cha_all", ca, cal, np.repeat("UNSCORED", ca.n_obs), ca.obs["Platform"].astype(str), criteria="C3 (batch = chemistry, bio = author cd8t_subcluster)")
del ca, m
# GSE266919: pool-A memory negatives and pool-C Tcm sensitivity
zh = load("GSE266919/GSE266919_CD8T.h5ad")
neg_a = set(pools[(pools.pool == "A_cross_cohort_50pct") & (pools.truth_class == "memory_negative")].cell_id.astype(str))
m = zh[zh.obs_names.astype(str).isin(neg_a)].copy(); assert m.n_obs == len(neg_a)
ml = m.obs["Subset"].astype(str)
emit("zhang_mem", m, ml, canon("GSE266919", "Subset", ml), m.obs.donor_id.astype(str), criteria="C4 (pool A negatives)")
t = zh[zh.obs["Subset"].astype(str) == "CD8_Tcm-CXCR4"].copy()
emit("zhang_tcm", t, t.obs["Subset"].astype(str), np.repeat("UNSCORED", t.n_obs), t.obs.donor_id.astype(str), criteria="pool C (reported, not scored)")
del zh, m, t
# Januszyk held-out CD8 (validation studies/cancers): 40,000-cell subsample stratified by study, for C3 (batch = study)
J = ad.read_h5ad(os.path.join(D, "januszyk2026", "intermediate", "januszyk_human_cd8_intermediate.h5ad"), backed="r")
o = J.obs; held = np.flatnonzero(o["split"].astype(str).values != "development")
per = o.iloc[held].groupby("study", observed=True).indices; k = 40000 / len(held); pick = []
for s, ii in per.items():
    n = max(1, int(round(len(ii) * k))); pick += list(held[rng.choice(ii, min(n, len(ii)), replace=False)])
pick = np.sort(np.array(pick)); Js = J[pick].to_memory()
Js.obs["donor_id"] = Js.obs["sample"].astype(str); Js.obs["sample_id"] = Js.obs["sample"].astype(str)
Js.obs["cancer_type"] = Js.obs["cancer"].astype(str); Js.obs["tissue"] = Js.obs["site"].astype(str); Js.obs["dataset"] = "Januszyk2026"
jl = Js.obs["cellType_fine"].astype(str)
emit("januszyk_heldout", Js, jl, np.repeat("UNSCORED", Js.n_obs), Js.obs["study"].astype(str),
     extra={"split": Js.obs["split"].astype(str).values}, criteria="C3 (batch = study, bio = published CD8 label)")

T = pd.concat(truth, ignore_index=True)
T.to_csv(os.path.join(OUT, "benchmarks", "_sealed", "truth.csv.gz"), index=False)
M = pd.DataFrame(manifest)
for i, r in M.iterrows():
    h = hashlib.md5(open(os.path.join(OUT, "benchmarks", r.file), "rb").read()).hexdigest(); M.loc[i, "md5"] = h
M.to_csv(os.path.join(OUT, "benchmarks", "eval", "eval_manifest.csv"), index=False)
print(M.to_string(index=False)); print("truth rows", len(T))
