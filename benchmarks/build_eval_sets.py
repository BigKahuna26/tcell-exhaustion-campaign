"""Build the frozen, label-free evaluation inputs and the sealed truth table for benchmarks/score.py (benchmark v2).

v2 (2 Dec 2026) replaces the v1 sets cha_ts(+_d50/_d25), cha_tmem, zhang_mem and zhang_tcm. v1 split each
memory-dilution pool into class-pure files: every cell of cha_tmem and zhang_mem was a memory negative, so a method
could read its own memory->Tpex rate before submitting, and v1 pool-B negatives were identifiable by chemistry and
sample. v2 ships MIXTURES that carry no metadata columns:
  cha_mix (+_d50, _d25)  all 16,599 GSE286827 tumour-specific CD8 + the 2,856 pool-B v2 memory negatives (5-prime Tmem
                         from the same samples), shuffled, opaque ids
  zhang_mix              the 16,599 pool-A memory negatives (GSE266919 Tn/Tem) + the 5,993 pool-C Tcm + 16,599 other
                         GSE266919 CD8 cells (every other Subset), shuffled, opaque ids
The kept v1 sets (zheng_val, _d50, _d25, zheng_chol_ss2, cha_all, januszyk_heldout) are rebuilt on the v1 random stream
(the retired sets' permutations are still drawn), so their ids and row order are identical to v1.

Inputs : staged benchmark h5ads ($TCELL_DATA/benchmarks/<acc>/...), memory_dilution_pools_v2.csv, the Januszyk CD8
         intermediate tier, canonical_maps.csv.
Outputs: <out>/benchmarks/eval/<set_id>.h5ad         raw counts; kept sets: obs = donor_id, sample_id, cancer_type,
                                                     tissue, batch; mixtures: no obs columns
         <out>/benchmarks/_sealed/truth_v2.csv.gz    set_id, cell_id, role, truth_raw, truth_canonical, donor_id,
                                                     cancer_type, batch, ...   (read ONLY by score.py)
         <out>/benchmarks/eval/eval_manifest.csv
Depth copies (_d50, _d25) are binomial thinnings of the integer counts. Seed 20261207 throughout.
Usage: python benchmarks/build_eval_sets.py --data $TCELL_DATA [--out DIR] [--write all|new]
  --write new  writes only the v2 mixtures; kept sets contribute truth rows (checked against v1 truth.csv.gz if present)
"""
import argparse, hashlib, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
ap = argparse.ArgumentParser(); ap.add_argument("--data", default=os.environ.get("TCELL_DATA")); ap.add_argument("--out")
ap.add_argument("--write", choices=["all", "new"], default="all"); ap.add_argument("--pools")
a = ap.parse_args(); D = a.data; OUT = a.out or D; WRITE_KEPT = a.write == "all"
SEED = 20261207; HERE = os.path.dirname(os.path.abspath(__file__))
cmap = pd.read_csv(os.path.join(HERE, "canonical_maps.csv"))
pools = pd.read_csv(a.pools or os.path.join(D, "benchmarks", "memory_dilution_pools_v2.csv"))
def canon(dataset, col, labels):
    m = cmap[(cmap.dataset == dataset) & (cmap.label_column == col)].set_index("author_label").canonical
    return labels.map(m).fillna("UNSCORED")
def load(rel, backed=None): return ad.read_h5ad(os.path.join(D, "benchmarks", rel), backed=backed)
rng = np.random.default_rng(SEED)                  # v1 stream (kept sets)
os.makedirs(os.path.join(OUT, "benchmarks", "eval"), exist_ok=True); os.makedirs(os.path.join(OUT, "benchmarks", "_sealed"), exist_ok=True)
truth, manifest = [], []


def emit(set_id, A, raw, canonical, batch, extra=None, criteria="", write=True, strip=False, stream=None, role="eval"):
    r = rng if stream is None else stream
    n = A.n_obs; order = r.permutation(n)
    ids = np.array(["%s_%06d" % (set_id, i) for i in range(n)])
    obs = pd.DataFrame({"donor_id": A.obs["donor_id"].astype(str).values[order],
                        "sample_id": A.obs["sample_id"].astype(str).values[order],
                        "cancer_type": A.obs["cancer_type"].astype(str).values[order],
                        "tissue": A.obs["tissue"].astype(str).values[order] if "tissue" in A.obs else "NA",
                        "batch": np.asarray(batch)[order]}, index=ids)
    p = os.path.join(OUT, "benchmarks", "eval", set_id + ".h5ad")
    if write:
        X = sp.csr_matrix(A.X[order]).astype(np.float32)
        E = ad.AnnData(X=X, obs=pd.DataFrame(index=ids) if strip else obs, var=pd.DataFrame(index=A.var_names.astype(str)))
        E.uns["set_id"] = set_id; E.uns["note"] = "label-free evaluation input; counts are raw integers stored as float32"
        E.write_h5ad(p, compression="gzip")
    else:
        p = os.path.join(D, "benchmarks", "eval", set_id + ".h5ad")   # kept set: already on disk
    t = pd.DataFrame({"set_id": set_id, "cell_id": ids, "original_id": A.obs_names.astype(str).values[order],
                      "dataset": A.obs["dataset"].astype(str).values[order], "role": np.asarray(role if not np.isscalar(role)
                      else np.repeat(role, n))[order],
                      "truth_raw": np.asarray(raw)[order], "truth_canonical": np.asarray(canonical)[order],
                      "donor_id": obs.donor_id.values, "cancer_type": obs.cancer_type.values, "batch": obs.batch.values})
    for k, v in (extra or {}).items(): t[k] = np.asarray(v)[order]
    truth.append(t); manifest.append({"set_id": set_id, "cells": n, "genes": A.n_vars, "criteria": criteria,
                                      "file": "eval/%s.h5ad" % set_id, "path": p})
    print(set_id, (n, A.n_vars), "written" if write else "kept (truth rows only)", flush=True)


def retire(n):
    rng.permutation(n)                             # a retired v1 set: draw its permutation so later sets keep v1 order


def thin(A, p, seed):
    r = np.random.default_rng(seed); X = sp.csr_matrix(A.X).copy()
    X.data = r.binomial(X.data.astype(np.int64), p).astype(np.float32); X.eliminate_zeros()
    B = A.copy(); B.X = X; return B


bk = None if WRITE_KEPT else "r"
# Zheng 2021 validation cancers (+ depth copies) and CHOL Smart-seq2 -- kept from v1
z = load("GSE156728/GSE156728_CD8T_validation.h5ad", bk); zl = z.obs["meta.cluster"].astype(str)
emit("zheng_val", z, zl, canon("GSE156728", "meta.cluster", zl), z.obs.donor_id.astype(str), criteria="C1 C2 C5 C6", write=WRITE_KEPT)
for p, tag in ((0.5, "d50"), (0.25, "d25")):
    emit("zheng_val_" + tag, thin(z, p, SEED + int(p * 100)) if WRITE_KEPT else z, zl, canon("GSE156728", "meta.cluster", zl),
         z.obs.donor_id.astype(str), criteria="C6", write=WRITE_KEPT)
zc = load("GSE156728/GSE156728_CD8T_validation_CHOL_SmartSeq2.h5ad", bk); zcl = zc.obs["meta.cluster"].astype(str)
emit("zheng_chol_ss2", zc, zcl, canon("GSE156728", "meta.cluster", zcl), zc.obs.donor_id.astype(str), criteria="C6 (platform)", write=WRITE_KEPT)
del z, zc

# GSE286827: retired v1 sets cha_ts, _d50, _d25 (16,599 each) and cha_tmem (all 4,927 non-tumour-specific Tmem)
c = load("GSE286827/GSE286827_TumorSpecific_CD8T.h5ad"); ca = load("GSE286827/GSE286827_CD8T_all.h5ad")
for _ in range(3): retire(c.n_obs)
retire(int(((ca.obs["cd8t_subcluster"].astype(str) == "Tmem") & ~ca.obs["in_tumor_specific_subset"].astype(bool)).sum()))
cal = ca.obs["cd8t_subcluster"].astype(str)
emit("cha_all", ca, cal, np.repeat("UNSCORED", ca.n_obs), ca.obs["Platform"].astype(str),
     criteria="C3 (batch = chemistry, bio = author cd8t_subcluster)", write=WRITE_KEPT)
# GSE266919: retired v1 sets zhang_mem (16,599) and zhang_tcm (5,993)
zh = load("GSE266919/GSE266919_CD8T.h5ad")
retire(int((pools.pool == "A_cross_cohort_50pct").sum() - c.n_obs)); retire(int((zh.obs["Subset"].astype(str) == "CD8_Tcm-CXCR4").sum()))
# Januszyk held-out CD8 (validation studies/cancers): 40,000-cell subsample stratified by study, for C3 (batch = study)
J = ad.read_h5ad(os.path.join(D, "januszyk2026", "intermediate", "januszyk_human_cd8_intermediate.h5ad"), backed="r")
o = J.obs; held = np.flatnonzero(o["split"].astype(str).values != "development")
per = o.iloc[held].groupby("study", observed=True).indices; k = 40000 / len(held); pick = []
for s, ii in per.items():
    n = max(1, int(round(len(ii) * k))); pick += list(held[rng.choice(ii, min(n, len(ii)), replace=False)])
pick = np.sort(np.array(pick)); Js = J[pick].to_memory() if WRITE_KEPT else J[pick]
jo = Js.obs.copy()
jo["donor_id"] = jo["sample"].astype(str); jo["sample_id"] = jo["sample"].astype(str)
jo["cancer_type"] = jo["cancer"].astype(str); jo["tissue"] = jo["site"].astype(str); jo["dataset"] = "Januszyk2026"
if WRITE_KEPT:
    Js.obs = jo
else:                                              # obs-only stand-in (no matrix read) for the truth rows
    Js = type("ObsOnly", (), {"obs": jo, "obs_names": jo.index, "n_obs": len(jo), "n_vars": J.n_vars})()
jl = jo["cellType_fine"].astype(str)
emit("januszyk_heldout", Js, jl, np.repeat("UNSCORED", len(jo)), jo["study"].astype(str).values,
     extra={"split": jo["split"].astype(str).values}, criteria="C3 (batch = study, bio = published CD8 label)", write=WRITE_KEPT)

# ---------------- v2 mixtures (own stream) ----------------
r2 = np.random.default_rng(SEED + 2)
pb = pools[pools.pool == "B_within_cohort_v2"]
negb = pb.loc[pb.truth_class == "memory_negative", "cell_id"].astype(str)
tsb = set(pb.loc[pb.truth_class != "memory_negative", "cell_id"].astype(str))
assert tsb == set(c.obs_names.astype(str)), "pool B v2 must contain every tumour-specific cell"
mb = ca[ca.obs_names.astype(str).isin(set(negb))].copy(); assert mb.n_obs == len(negb)
mb = mb[:, c.var_names].copy()
cmix = ad.concat([c, mb], join="outer", merge="first"); cmix.obs_names_make_unique()
cl = pd.Series(np.r_[c.obs["tpex_subcluster"].astype(str).values, mb.obs["cd8t_subcluster"].astype(str).values], index=cmix.obs_names)
ccan = np.r_[canon("GSE286827", "tpex_subcluster", c.obs["tpex_subcluster"].astype(str)).values, np.repeat("memory", mb.n_obs)]
crole = np.r_[np.repeat("ts", c.n_obs), np.repeat("neg_B", mb.n_obs)]
emit("cha_mix", cmix, cl.values, ccan, cmix.obs.donor_id.astype(str), criteria="C1 C2 C4 C5 C6 (mixture: tumour-specific + pool-B negatives)",
     strip=True, stream=r2, role=crole)
for p, tag in ((0.5, "d50"), (0.25, "d25")):
    emit("cha_mix_" + tag, thin(cmix, p, SEED + 3 + int(p * 100)), cl.values, ccan, cmix.obs.donor_id.astype(str), criteria="C6",
         strip=True, stream=r2, role=crole)
del c, ca, mb, cmix
pa = pools[(pools.pool == "A_cross_cohort_50pct") & (pools.truth_class == "memory_negative")].cell_id.astype(str)
sub = zh.obs["Subset"].astype(str)
is_a = zh.obs_names.astype(str).isin(set(pa)); is_c = (sub == "CD8_Tcm-CXCR4").values
other = np.flatnonzero(~sub.isin(["CD8_Tn-CCR7", "CD8_Tem-CCL4", "CD8_Tcm-CXCR4"]).values)
dist = np.zeros(zh.n_obs, bool); dist[np.sort(r2.choice(other, int(is_a.sum()), replace=False))] = True
keep = is_a | is_c | dist; zm = zh[keep].copy()
zrole = np.where(is_a[keep], "neg_A", np.where(is_c[keep], "pool_C", "distractor"))
zcan = np.where(zrole == "neg_A", canon("GSE266919", "Subset", zm.obs["Subset"].astype(str)).values, "UNSCORED")
emit("zhang_mix", zm, zm.obs["Subset"].astype(str).values, zcan, zm.obs.donor_id.astype(str),
     criteria="C4 (mixture: pool-A negatives + pool-C Tcm + other Zhang CD8)", strip=True, stream=r2, role=zrole)
del zh, zm

T = pd.concat(truth, ignore_index=True)
T.to_csv(os.path.join(OUT, "benchmarks", "_sealed", "truth_v2.csv.gz"), index=False)
M = pd.DataFrame(manifest)
for i, r in M.iterrows():
    M.loc[i, "md5"] = hashlib.md5(open(r.path, "rb").read()).hexdigest()
M.drop(columns="path").to_csv(os.path.join(OUT, "benchmarks", "eval", "eval_manifest.csv"), index=False)
print(M.drop(columns="path").to_string(index=False)); print("truth rows", len(T))
v1 = os.path.join(D, "benchmarks", "_sealed", "truth.csv.gz")
if os.path.exists(v1):                             # kept sets must be identical to v1
    T1 = pd.read_csv(v1, low_memory=False); cols = ["set_id", "cell_id", "original_id", "truth_raw", "truth_canonical", "donor_id", "batch"]
    for s in ("zheng_val", "zheng_val_d50", "zheng_val_d25", "zheng_chol_ss2", "cha_all", "januszyk_heldout"):
        x = T[T.set_id == s][cols].astype(str).reset_index(drop=True); y = T1[T1.set_id == s][cols].astype(str).reset_index(drop=True)
        print("kept set %-17s identical to v1: %s" % (s, x.equals(y)))
