"""epigenetic_complex_map.csv - the 220 Baxter-screen human regulators annotated with
complex memberships and with their edges to TFs, evidence_type on every edge.

Pre-registered positive controls (declared before the data were touched):
  PBAF  = ARID2, PBRM1, BRD7   must come out as ONE complex
  PRC2  = EZH2, SUZ12, EED, JARID2   is the second test
Both are reported with a permutation null.
Baxter's screen is FUNCTIONAL PERTURBATION data; PBAF here is a positive control for the
METHOD, not a discovery target.
"""
import os
import pandas as pd, numpy as np, json, pathlib, itertools, collections, sys, os, re
sys.path.append(os.getcwd())
import interaction_layers as il

DATA = pathlib.Path(os.environ.get("TCELL_DATA",
                    "/Users/trentoncampos/Documents/tcell-exhaustion-data"))
OUT = pathlib.Path("reference")
rng = np.random.default_rng(0)

# ---- screened regulators
bax = pd.read_csv(DATA/"reference/baxter_epi_reference.csv")
SYM = "target_human"
print("using symbol column:", SYM)
_raw = [str(x) for x in bax[SYM].dropna()]
EPI = sorted({t.strip() for x in _raw for t in re.split(r"[;,]", x) if t.strip() and t.strip().lower() != "nan"})
print(f"screen rows={len(bax)} | target_human non-null={bax[SYM].notna().sum()} | "
      f"unique symbols after splitting multi-symbol entries={len(EPI)}")
print("unique human symbols:", len(EPI))
CHRONIC = sorted({s for s in bax.loc[bax["chronic_selective"].astype(str).str.lower().isin(["true","yes","1"]), SYM].dropna().astype(str)})
print("chronic-selective:", CHRONIC)

# ---- complexes: membership uses ALL complexes (no size cap; the cap applies only to
#      pairwise edge expansion in interactions_human.csv)
cx = pd.read_csv("raw/complexes.tsv", sep="\t", dtype=str, keep_default_na=False)
cx["members"] = cx["components_genesymbols"].apply(lambda s: sorted({g for g in s.split("_") if g}))
cx["n_members"] = cx["members"].apply(len)
# 40,702 of 52,086 OmniPath complex records carry an EMPTY name. Keying on `name` would
# merge them all into one pseudo-complex and make every pair of proteins "share a
# complex" - the null hit rate was 97% before this was fixed. Key on the component set.
cx["cxid"] = [n.strip() if n.strip() else "UNNAMED:" + c
              for n, c in zip(cx["name"], cx["components_genesymbols"])]
gene2cx = collections.defaultdict(list)
for cid, mem in zip(cx["cxid"], cx["members"]):
    for g in mem:
        gene2cx[g].append(cid)
gene2cx = {g: sorted(set(v)) for g, v in gene2cx.items()}
# short stable IDs so the map carries references, not 900-character component strings
cx = cx.sort_values("cxid").reset_index(drop=True)
cx["short_id"] = [f"CX{i+1:05d}" for i in range(len(cx))]
SHORT = dict(zip(cx["cxid"], cx["short_id"]))
cx_label = dict(zip(cx["cxid"], cx["name"]))
print(f"complex records={len(cx)} | with empty name={(cx['name'].str.strip()=='').sum()} | "
      f"unique component-set keys={cx['cxid'].nunique()}")

annotated = [g for g in EPI if g in gene2cx]
print(f"\nCOMPLEX ANNOTATION: {len(annotated)}/{len(EPI)} screened regulators have >=1 complex; "
      f"{len(EPI)-len(annotated)} have none")

# ---- TF universe: CollecTRI regulators (genes that appear as the source of a tf_target edge)
ia = il.load_interactions("reference/interactions_human.csv")
TFS = set(ia.loc[ia.evidence_type == "tf_target", "gene_a"])
print("TF universe (CollecTRI regulators):", len(TFS))

# ---- rows: one per (regulator, partner, evidence_type)
rows = []
epi_set = set(EPI)
touch = ia[(ia.gene_a.isin(epi_set) | ia.gene_b.isin(epi_set))]
for r in touch.itertuples(index=False):
    for reg, partner in ((r.gene_a, r.gene_b), (r.gene_b, r.gene_a)):
        if reg not in epi_set:
            continue
        rows.append(dict(
            regulator=reg, partner=partner, evidence_type=r.evidence_type,
            prior_source=r.prior_source, is_directed=r.is_directed,
            direction=("regulator_to_partner" if (r.is_directed and reg == r.gene_a)
                       else ("partner_to_regulator" if r.is_directed else "undirected")),
            partner_is_tf=partner in TFS, partner_is_screened_regulator=partner in epi_set,
            sources=r.sources, n_sources=r.n_sources, n_references=r.n_references,
            curation_effort=r.curation_effort,
            shared_complex_ids=(";".join(sorted(SHORT[c] for c in
                                 set(gene2cx.get(reg, [])) & set(gene2cx.get(partner, []))))
                                if r.evidence_type == "shared_complex" else ""),
            detail=str(r.detail)[:300],
            regulator_is_chronic_selective=reg in CHRONIC,
        ))
emap = pd.DataFrame(rows).drop_duplicates(subset=["regulator", "partner", "evidence_type"])
emap["regulator_complex_ids"] = emap.regulator.map(
    lambda g: ";".join(sorted(SHORT[c] for c in gene2cx.get(g, []))))
emap["n_regulator_complexes"] = emap.regulator.map(lambda g: len(gene2cx.get(g, [])))
il.validate_edge_table(emap.rename(columns={"regulator": "gene_a", "partner": "gene_b"}))
emap = emap.sort_values(["regulator", "evidence_type", "partner"]).reset_index(drop=True)
emap.to_csv("epigenetic_complex_map.csv", index=False)

# companion definitions for every complex referenced by the map
used = set()
for v in emap.regulator_complex_ids:
    used.update(x for x in str(v).split(";") if x)
defs = cx[cx.short_id.isin(used)][["short_id", "name", "components_genesymbols",
                                   "n_members", "sources", "references"]].copy()
defs = defs.rename(columns={"short_id": "complex_id", "components_genesymbols": "members"})
defs["contains_screened_regulator"] = [
    len(set(m.split("_")) & set(EPI)) for m in defs.members]
defs.to_csv("reference/complex_definitions.csv", index=False)
print(f"complex_definitions.csv: {len(defs)} complexes referenced by the map")

# regulators with no edge of any kind
with_edge = set(emap.regulator)
print(f"EDGE COVERAGE: {len(with_edge)}/{len(EPI)} regulators have >=1 OmniPath edge; "
      f"{len(EPI)-len(with_edge)} have none")
print("\nrows:", len(emap))
print(emap.evidence_type.value_counts().to_string())
print("\nedges to TFs by type:")
print(emap[emap.partner_is_tf].evidence_type.value_counts().to_string())

# ---------------- pre-registered controls -------------------------------------
CX_SIZE = dict(zip(cx["cxid"], cx["n_members"]))
MAX_COMPLEX_SIZE = 25     # same cap as the pairwise expansion in interactions_human.csv

def shared_complexes(genes, max_size=None):
    """Complexes containing ALL of `genes`. With `max_size`, ignore aggregate records
    larger than that - OmniPath carries 90+ member aggregates in which almost any two
    chromatin proteins co-occur, so an uncapped hit is weak evidence of a real complex."""
    sets = [set(gene2cx.get(g, [])) for g in genes]
    if not all(sets):
        return []
    sh = set.intersection(*sets)
    if max_size is not None:
        sh = {c for c in sh if CX_SIZE.get(c, 10**9) <= max_size}
    return sorted(sh)

PROTEOME_POOL = sorted(gene2cx)          # every human gene with >=1 complex annotation

def _null(pool, k, n_perm, max_size=None):
    hits = 0
    pool = np.asarray(pool)
    for _ in range(n_perm):
        if shared_complexes(rng.choice(pool, k, replace=False), max_size=max_size):
            hits += 1
    return hits

def control(name, genes, n_perm=10000):
    """Two nulls, because they answer different questions.

    `proteome` - k genes drawn from all human genes with any complex annotation. Tests
      whether the complex layer recovers a known complex AT ALL.
    `chromatin` - k genes drawn from the screened regulators that have any complex
      annotation. Tests whether recovery is SPECIFIC among chromatin regulators, who are
      in overlapping complexes by construction. This is the harder and more honest test.
    """
    sh = shared_complexes(genes)
    k = len(genes)
    res = dict(control=name, genes=genes, k=k,
               all_annotated=all(g in gene2cx for g in genes),
               n_shared_complexes=len(sh),
               shared_complex_labels=sorted({cx_label.get(c, c) or c for c in sh})[:12],
               n_perm=n_perm, p_resolution_floor=1 / (n_perm + 1))
    shc = shared_complexes(genes, max_size=MAX_COMPLEX_SIZE)
    res["n_shared_complexes_size_capped"] = len(shc)
    res["shared_complex_labels_size_capped"] = sorted({cx_label.get(c, c) or c for c in shc})[:12]
    res["max_complex_size_for_capped_test"] = MAX_COMPLEX_SIZE
    for lab, pool in (("proteome", PROTEOME_POOL), ("chromatin", annotated)):
        hc = _null(pool, k, n_perm, max_size=MAX_COMPLEX_SIZE)
        res[f"null_{lab}_hit_rate_size_capped"] = hc / n_perm
        res[f"p_perm_{lab}_size_capped"] = (1 + hc) / (n_perm + 1)
        h = _null(pool, k, n_perm)
        res[f"null_{lab}_pool_size"] = len(pool)
        res[f"null_{lab}_hit_rate"] = h / n_perm
        res[f"p_perm_{lab}"] = (1 + h) / (n_perm + 1)
    res["verdict_proteome"] = ("PASS" if (len(sh) > 0 and res["p_perm_proteome"] < 0.05)
                               else ("FAIL_not_recovered" if len(sh) == 0 else "RECOVERED_BUT_NOT_ENRICHED"))
    res["verdict_chromatin"] = ("PASS" if (len(sh) > 0 and res["p_perm_chromatin"] < 0.05)
                                else ("FAIL_not_recovered" if len(sh) == 0 else "RECOVERED_BUT_NOT_ENRICHED"))
    return res

ctrls = [control("PBAF", ["ARID2", "PBRM1", "BRD7"]),
         control("PRC2", ["EZH2", "SUZ12", "EED", "JARID2"]),
         control("PRC2_core_no_JARID2", ["EZH2", "SUZ12", "EED"])]
print("\n==== PRE-REGISTERED CONTROLS ====")
for c in ctrls:
    print(f"{c['control']}: {c['n_shared_complexes']} shared complex(es) {c['shared_complex_labels'][:4]}")
    print(f"   vs proteome  null hit {c['null_proteome_hit_rate']:.4f}  P={c['p_perm_proteome']:.2e}  {c['verdict_proteome']}")
    print(f"   vs chromatin null hit {c['null_chromatin_hit_rate']:.4f}  P={c['p_perm_chromatin']:.2e}  {c['verdict_chromatin']}")
    print(f"   SIZE-CAPPED (<={c['max_complex_size_for_capped_test']} members): {c['n_shared_complexes_size_capped']} complex(es) "
          f"{c['shared_complex_labels_size_capped'][:3]} | P_proteome={c['p_perm_proteome_size_capped']:.2e} "
          f"P_chromatin={c['p_perm_chromatin_size_capped']:.2e}")

summary = dict(
    n_screened_unique_symbols=len(EPI),
    n_with_complex_annotation=len(annotated),
    n_without_complex_annotation=len(EPI) - len(annotated),
    n_with_any_omnipath_edge=len(with_edge),
    n_without_any_omnipath_edge=len(EPI) - len(with_edge),
    n_map_rows=len(emap),
    rows_per_evidence_type=emap.evidence_type.value_counts().to_dict(),
    n_edges_to_tfs=int(emap.partner_is_tf.sum()),
    n_distinct_tf_partners=int(emap.loc[emap.partner_is_tf, "partner"].nunique()),
    tf_universe_size=len(TFS),
    chronic_selective=CHRONIC,
    chronic_selective_with_complex=[g for g in CHRONIC if g in gene2cx],
    controls=ctrls,
)
json.dump(summary, open("reference/epigenetic_map_summary.json", "w"), indent=2, default=str)
print("\nchronic-selective with complex annotation:",
      len(summary["chronic_selective_with_complex"]), "/", len(CHRONIC))
