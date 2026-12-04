
"""Per-contrast coverage and separation, Januszyk CD8 DEVELOPMENT cells only.

ELIGIBILITY RULES ARE FROZEN HERE, BEFORE ANY VALIDATION DATA IS TOUCHED.
Nothing in this script reads the validation split or any sealed label file.
"""
import json, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

D = "/Users/trentoncampos/Documents/tcell-exhaustion-data/januszyk2026"
A = ad.read_h5ad(f"{D}/full/januszyk_human_lymphoid_full.h5ad", backed="r")
CD8 = ["Lym T CD8+/GZMK+", "Lym T CD8+/GZMB+", "Lym T CD8+/ISG15+"]

# --- split by (study, cancer), never study alone -----------------------------------
spl = pd.read_csv(f"{D}/metadata/januszyk_split_v1.csv")
obs = A.obs.copy()
obs["_row"] = np.arange(len(obs))
m = obs.merge(spl[["study", "cancer", "split"]].drop_duplicates(),
              on=["study", "cancer"], how="left", validate="many_to_one", suffixes=("", "_j"))
assert len(m) == len(obs), "split join duplicated rows"
sel = m[(m.cellType_fine.isin(CD8)) & (m["split_j"].fillna(m["split"]) == "development")]
rows = sel["_row"].to_numpy()
print("CD8 development cells:", len(rows), flush=True)

MOD = {
 "cyt":  ["GZMB","PRF1","GNLY","NKG7","KLRD1","FGFBP2","GZMH","KLRG1","FCGR3A","CST7"],
 "exh":  ["PDCD1","HAVCR2","LAG3","TIGIT","CTLA4","ENTPD1","LAYN","CXCL13","TNFRSF9","CD38","BTLA","CD160"],
 "term": ["ENTPD1","LAYN","HAVCR2","TOX","CXCL13","TIGIT"],
 "prog": ["TCF7","IL7R","SELL","CCR7","LEF1"],
}
GD = ["TRDC","TRGC1","TRGC2"]
var = list(A.var_names); vix = {g: i for i, g in enumerate(var)}
need = sorted({g for v in MOD.values() for g in v} | set(GD))
need = [g for g in need if g in vix]
cols = [vix[g] for g in need]

X = A.file["X"] if hasattr(A, "file") else None
Xd = ad.io.sparse_dataset(A.file["X"])
tot = np.zeros(len(rows)); sub = np.zeros((len(rows), len(cols)))
B = 20000
for s in range(0, len(rows), B):
    idx = rows[s:s+B]
    blk = Xd[idx]
    blk = sp.csr_matrix(blk) if not sp.issparse(blk) else blk
    tot[s:s+B] = np.asarray(blk.sum(axis=1)).ravel()       # library size over ALL genes
    sub[s:s+B] = np.asarray(blk[:, cols].todense())
    if s % 100000 == 0: print("  ", s, flush=True)
print("expression loaded", flush=True)

cp = np.log1p(sub / np.maximum(tot, 1)[:, None] * 1e4)
gi = {g: i for i, g in enumerate(need)}
def score(name):
    gs = [gi[g] for g in MOD[name] if g in gi]
    z = cp[:, gs]
    z = (z - z.mean(0)) / np.maximum(z.std(0), 1e-9)
    return z.mean(1)
S = {k: score(k) for k in MOD}
raw = {g: sub[:, gi[g]] for g in GD if g in gi}

meta = sel[["sample","study","cancer"]].reset_index(drop=True)
# documented gamma-delta rule
gd = (raw.get("TRDC", 0) >= 2) & ((raw.get("TRGC1", 0) + raw.get("TRGC2", 0)) >= 1)
keep = ~gd
print("gamma-delta excluded:", int(gd.sum()), flush=True)

cyt, exh, term, prog = S["cyt"], S["exh"], S["term"], S["prog"]
pool = keep & (cyt >= np.quantile(cyt[keep], 0.60))
lo, hi = np.quantile(exh[pool], [0.20, 0.80])
pop = np.array(["other"]*len(cyt), dtype=object)
pop[pool & (exh >= hi)] = "tex_eff"
pop[pool & (exh <= lo)] = "te_conv"
# terminal exhausted: defined on ALL CD8 dev, not inside the cytotoxic-high pool
t_hi = np.quantile(term[keep], 0.80); e_hi = np.quantile(exh[keep], 0.80)
p_lo = np.quantile(prog[keep], 0.40)
tterm = keep & (term >= t_hi) & (exh >= e_hi) & (prog <= p_lo) & (pop == "other")
pop[tterm] = "tex_term"
meta["pop"] = pop
print(pd.Series(pop).value_counts().to_string(), flush=True)

out = {"n_cd8_development": int(len(rows)), "n_gamma_delta_excluded": int(gd.sum()),
       "module_definitions": MOD, "gamma_delta_rule": "TRDC>=2 & TRGC1+TRGC2>=1",
       "eligibility_frozen_before_validation": True, "validation_touched": False,
       "populations": {k: int((pop == k).sum()) for k in ["tex_eff","te_conv","tex_term"]},
       "contrasts": {}}

MIN_CELLS = 20
for cname, a, b in [("tex_eff_vs_te_conv","tex_eff","te_conv"),
                    ("tex_eff_vs_tex_term","tex_eff","tex_term")]:
    sub_m = meta[meta.pop_.isin([a,b])] if "pop_" in meta else meta[meta["pop"].isin([a,b])]
    ct = sub_m.groupby(["sample","pop"]).size().unstack(fill_value=0)
    paired = ct[(ct.get(a,0) >= MIN_CELLS) & (ct.get(b,0) >= MIN_CELLS)]
    ps = set(paired.index)
    pm = sub_m[sub_m["sample"].isin(ps)]
    # separation, per contrast, on a discriminating score computed per paired sample
    axis = exh if b == "te_conv" else term
    dfs = []
    for smp, g in pm.groupby("sample"):
        ia = g.index[g["pop"] == a]; ib = g.index[g["pop"] == b]
        va, vb = axis[ia], axis[ib]
        sd = np.sqrt((va.var(ddof=1) + vb.var(ddof=1)) / 2)
        dfs.append(((va.mean() - vb.mean()) / sd) if sd > 0 else np.nan)
    dfs = np.array([d for d in dfs if np.isfinite(d)])
    out["contrasts"][cname] = {
      "arm_a": a, "arm_b": b,
      "n_cells_a": int((meta["pop"] == a).sum()), "n_cells_b": int((meta["pop"] == b).sum()),
      "n_samples_any": int(sub_m["sample"].nunique()),
      "n_samples_paired_both_arms_ge%d" % MIN_CELLS: int(len(paired)),
      "n_studies_paired": int(pm["study"].nunique()),
      "n_cancers_paired": int(pm["cancer"].nunique()),
      "n_donors": "UNAVAILABLE - no donor column in Januszyk obs; sample is the finest unit",
      "paired_effect_median": float(np.median(dfs)) if len(dfs) else None,
      "paired_effect_iqr": [float(np.percentile(dfs,25)), float(np.percentile(dfs,75))] if len(dfs) else None,
      "frac_paired_samples_same_sign": float((dfs > 0).mean()) if len(dfs) else None,
      "separation_axis": "exhaustion module" if b == "te_conv" else "terminal module",
    }
json.dump(out, open("contrast_coverage.json","w"), indent=1)
print(json.dumps(out["contrasts"], indent=1))
