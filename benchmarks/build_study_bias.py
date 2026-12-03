"""reference/protein_study_bias.csv - per-gene degree in each evidence layer,
distinct PMID count and summed curation effort. The control universe for step 2."""
import pandas as pd, numpy as np, json, pathlib, collections

OUT = pathlib.Path("reference")
df = pd.read_csv(OUT/"interactions_human.csv", dtype={"pmids": str, "sources": str}, keep_default_na=False)
etypes = sorted(df.evidence_type.unique())

deg = collections.defaultdict(lambda: collections.defaultdict(set))   # gene -> etype -> partners
pm  = collections.defaultdict(set)                                    # gene -> pmids
srcs= collections.defaultdict(set)
ce  = collections.Counter()
ne  = collections.Counter()

for a, b, et, pmids, sources, c in zip(df.gene_a, df.gene_b, df.evidence_type,
                                       df.pmids, df.sources, df.curation_effort):
    deg[a][et].add(b); deg[b][et].add(a)
    ne[a] += 1; ne[b] += 1
    ce[a] += int(c); ce[b] += int(c)
    if pmids:
        s = set(pmids.split(";")); pm[a] |= s; pm[b] |= s
    if sources:
        s = set(sources.split(";")); srcs[a] |= s; srcs[b] |= s

rows = []
for g, d in deg.items():
    r = dict(gene=g)
    for et in etypes:
        r[f"degree_{et}"] = len(d.get(et, ()))
    allp = set().union(*d.values()) if d else set()
    r.update(degree_total_distinct_partners=len(allp), n_edge_rows=ne[g],
             n_distinct_pmids=len(pm[g]), n_distinct_sources=len(srcs[g]),
             sum_curation_effort=int(ce[g]))
    rows.append(r)

bias = pd.DataFrame(rows).sort_values("gene").reset_index(drop=True)
# study-volume deciles (10 = best studied); ties broken by degree then curation effort
for col, name in [("n_distinct_pmids", "pmid_decile"),
                  ("degree_total_distinct_partners", "degree_decile")]:
    rk = bias[col].rank(method="average", pct=True)
    bias[name] = np.ceil(rk * 10).clip(1, 10).astype(int)
bias["top_decile_pmids"] = bias.pmid_decile == 10
bias["top_decile_degree"] = bias.degree_decile == 10
bias["retrieval_date"] = df.retrieval_date.iloc[0]
bias.to_csv(OUT/"protein_study_bias.csv", index=False)
print("genes:", len(bias), "| cols:", len(bias.columns))
print(bias[["n_distinct_pmids", "degree_total_distinct_partners", "sum_curation_effort"]].describe().round(1).to_string())
print("\ntop 10 by PMIDs:")
print(bias.nlargest(10, "n_distinct_pmids")[["gene", "n_distinct_pmids", "degree_total_distinct_partners"]].to_string(index=False))
print("\nSpearman(degree, pmids):",
      round(bias.degree_total_distinct_partners.corr(bias.n_distinct_pmids, method="spearman"), 3))
