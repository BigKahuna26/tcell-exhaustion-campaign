"""Build reference/interactions_human.csv - one row per (gene_a, gene_b, evidence_type).

Sources: OmniPath web service (omnipathdb.org), retrieved once, frozen.
Evidence types are a CLOSED vocabulary; they are never merged into one score.
"""
import pandas as pd, numpy as np, itertools, json, pathlib, collections

RAW = pathlib.Path("raw"); OUT = pathlib.Path("reference"); OUT.mkdir(exist_ok=True)
RETRIEVAL = RAW.joinpath("RETRIEVAL_DATE.txt").read_text().strip()

EVIDENCE_VOCAB = [
    "physical_binding", "ligand_receptor", "shared_complex", "tf_target",
    "phosphorylation", "dephosphorylation", "acetylation", "deacetylation",
    "methylation", "demethylation", "ubiquitination", "deubiquitination",
    "sumoylation", "cleavage", "other_ptm",
]
MOD_MAP = {
    "phosphorylation": "phosphorylation", "dephosphorylation": "dephosphorylation",
    "acetylation": "acetylation", "deacetylation": "deacetylation",
    "methylation": "methylation", "trimethylation": "methylation",
    "demethylation": "demethylation",
    "ubiquitination": "ubiquitination", "polyubiquitination": "ubiquitination",
    "monoubiquitination": "ubiquitination", "deubiquitination": "deubiquitination",
    "sumoylation": "sumoylation", "cleavage": "cleavage",
}

def split_refs(s):
    """OmniPath reference strings are 'SOURCE:PMID;SOURCE:PMID'. Return (distinct PMIDs, distinct source:pmid pairs)."""
    if not isinstance(s, str) or not s:
        return [], 0
    pairs = {p for p in s.split(";") if p}
    pmids = sorted({p.split(":")[-1] for p in pairs})
    return pmids, len(pairs)

def norm_sources(s):
    if not isinstance(s, str) or not s:
        return "", 0
    toks = sorted({t for t in s.split(";") if t})
    return ";".join(toks), len(toks)

skipped = collections.Counter()
ACC = {}
def add(a, b, etype, *, directed, stim=None, inhib=None, sources="", refs="",
        curation=None, curation_computed=False, detail=""):
    """Accumulate one observation onto the (gene_a, gene_b, evidence_type) edge."""
    if not isinstance(a, str) or not isinstance(b, str) or not a or not b:
        return
    if a == b:
        return                      # self-loops carry no interaction information here
    if ";" in a or ";" in b:
        skipped["ambiguous_or_complex_entity"] += 1
        return
    if not directed:
        a, b = sorted([a, b])
    pmids, pairs = split_refs(refs)
    src, _ = norm_sources(sources)
    k = (a, b, etype)
    e = ACC.get(k)
    if e is None:
        e = ACC[k] = dict(directed=bool(directed), stim=set(), inhib=set(),
                          sources=set(), pmids=set(), curation=0,
                          curation_computed=False, detail=set(), n_merged=0)
    e["n_merged"] += 1
    e["directed"] = e["directed"] or bool(directed)
    if stim is not None: e["stim"].add(bool(stim))
    if inhib is not None: e["inhib"].add(bool(inhib))
    e["sources"].update(t for t in src.split(";") if t)
    e["pmids"].update(pmids)
    e["curation"] = max(e["curation"], pairs if curation is None else curation)
    e["curation_computed"] = e["curation_computed"] or curation_computed or (curation is None)
    if detail: e["detail"].add(detail)

# ---- 1. post-translational signalling (omnipath + pathwayextra + kinaseextra) -> physical_binding
sig = pd.read_csv(RAW/"ia_signalling.tsv", sep="\t", dtype=str, keep_default_na=False)
assert set(sig["type"].unique()) <= {"post_translational"}, sig["type"].unique()
for r in sig.itertuples(index=False):
    add(r.source_genesymbol, r.target_genesymbol, "physical_binding",
        directed=(r.is_directed == "True"),
        stim=(r.is_stimulation == "True"), inhib=(r.is_inhibition == "True"),
        sources=r.sources, refs=r.references, curation=int(r.curation_effort))

# ---- 2. ligand-receptor
lr = pd.read_csv(RAW/"ia_ligrec.tsv", sep="\t", dtype=str, keep_default_na=False)
for r in lr.itertuples(index=False):
    add(r.source_genesymbol, r.target_genesymbol, "ligand_receptor",
        directed=True, stim=(r.is_stimulation == "True"), inhib=(r.is_inhibition == "True"),
        sources=r.sources, refs=r.references, curation=int(r.curation_effort))

# ---- 3. TF -> target (CollecTRI)
ct = pd.read_csv(RAW/"ia_collectri.tsv", sep="\t", dtype=str, keep_default_na=False)
assert set(ct["type"].unique()) <= {"transcriptional"}, ct["type"].unique()
for r in ct.itertuples(index=False):
    add(r.source_genesymbol, r.target_genesymbol, "tf_target",
        directed=True, stim=(r.is_stimulation == "True"), inhib=(r.is_inhibition == "True"),
        sources=r.sources, refs=r.references, curation=int(r.curation_effort))

# ---- 4. enzyme-substrate PTMs
es = pd.read_csv(RAW/"enzsub.tsv", sep="\t", dtype=str, keep_default_na=False)
for r in es.itertuples(index=False):
    et = MOD_MAP.get(r.modification, "other_ptm")
    res = f"{r.residue_type}{r.residue_offset}" if r.residue_type else ""
    add(r.enzyme_genesymbol, r.substrate_genesymbol, et, directed=True,
        sources=r.sources, refs=r.references, curation_computed=True,
        detail=f"modification={r.modification};residue={res}")

# ---- 5. complexes -> shared_complex (all within-complex pairs)
MAX_COMPLEX_SIZE = 25
cx = pd.read_csv(RAW/"complexes.tsv", sep="\t", dtype=str, keep_default_na=False)
cx["members"] = cx["components_genesymbols"].apply(lambda s: sorted({g for g in s.split("_") if g}))
cx["n_members"] = cx["members"].apply(len)
big = cx[cx.n_members > MAX_COMPLEX_SIZE]
skipped["complexes_over_size_cap"] = len(big)
skipped["genes_only_in_oversize_complexes"] = 0  # filled below
cx_use = cx[(cx.n_members >= 2) & (cx.n_members <= MAX_COMPLEX_SIZE)]
for r in cx_use.itertuples(index=False):
    for a, b in itertools.combinations(r.members, 2):
        add(a, b, "shared_complex", directed=False, sources=r.sources, refs=r.references,
            curation_computed=True, detail=f"complex={r.name}")

recs = []
for (a, b, et), e in ACC.items():
    recs.append(dict(
        gene_a=a, gene_b=b, evidence_type=et, is_directed=e["directed"],
        is_stimulation=(True in e["stim"]) if e["stim"] else None,
        is_inhibition=(True in e["inhib"]) if e["inhib"] else None,
        sources=";".join(sorted(e["sources"])), n_sources=len(e["sources"]),
        pmids=";".join(sorted(e["pmids"])), n_references=len(e["pmids"]),
        curation_effort=int(e["curation"]), curation_effort_computed=e["curation_computed"],
        detail="|".join(sorted(e["detail"]))[:2000], n_merged=e["n_merged"]))
df = pd.DataFrame(recs)
print("collapsed edge rows:", len(df))
assert set(df.evidence_type.unique()) <= set(EVIDENCE_VOCAB), set(df.evidence_type.unique()) - set(EVIDENCE_VOCAB)
df["prior_source"] = "OmniPath"
df["retrieval_date"] = RETRIEVAL
df = df.sort_values(["evidence_type", "gene_a", "gene_b"]).reset_index(drop=True)
df.to_csv(OUT/"interactions_human.csv", index=False)

counts = df.evidence_type.value_counts().to_dict()
meta = dict(retrieval_date=RETRIEVAL, n_edges=len(df),
            n_unique_gene_pairs=int(df.groupby(["gene_a", "gene_b"]).ngroups),
            n_genes=int(pd.unique(df[["gene_a", "gene_b"]].values.ravel()).size),
            evidence_type_counts=counts, evidence_vocabulary=EVIDENCE_VOCAB,
            max_complex_size=MAX_COMPLEX_SIZE,
            complexes_total=int(len(cx)), complexes_used=int(len(cx_use)),
            complexes_over_cap=int(len(big)),
            notes=dict(skipped=dict(skipped)))
json.dump(meta, open(OUT/"interactions_human_meta.json", "w"), indent=2)
print(json.dumps(counts, indent=2))
print("rows:", len(df), "pairs:", meta["n_unique_gene_pairs"], "genes:", meta["n_genes"])
print("file MB:", round((OUT/"interactions_human.csv").stat().st_size/1e6, 1))
