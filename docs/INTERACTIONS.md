# Stage 3 interaction-layer infrastructure

Built 2026-12-03. CD8 only. Priors retrieved from OmniPath (omnipathdb.org) on
**2026-12-03T15:59:41Z** and frozen; every row of `interactions_human.csv` carries that
timestamp.

The one rule this infrastructure exists to enforce:

> **Evidence that a relationship EXISTS is always a database prior and is never
> subset-specific. Evidence that something CHANGES between subsets is always a statistic
> on expression across donors, and a changed correlation is not evidence of a changed
> interaction.** scRNA-seq observes neither binding, nor phosphorylation, nor complex
> assembly, nor localisation.

---

## 0. Files

| file | what it is |
|---|---|
| [interactions_human.csv]({{!artifact:434d3082-93af-4e8a-b984-625e211ad8e4}}) | the frozen edge table, 514,290 rows, one per (edge, evidence_type) |
| [interactions_human_meta.json]({{!artifact:39036803-b328-480b-bf2e-9d4f6b375d3b}}) | retrieval date, row counts per evidence_type, vocabulary, complex cap |
| [protein_study_bias.csv]({{!artifact:045fadfa-45ab-4fe3-af2b-7c16f6bd17a6}}) | per-gene degree in each layer, PMID count, curation effort, deciles |
| [epigenetic_complex_map.csv]({{!artifact:1ce75055-29e0-4ba1-88b0-06f3e980f537}}) | the 220 screened regulators, complex memberships and edges to TFs |
| [complex_definitions.csv]({{!artifact:7623b67f-06f0-4634-bfbb-4a050cf476a8}}) | the 3,646 complexes referenced by the map |
| [epigenetic_map_summary.json]({{!artifact:01fb2a33-ad9f-49da-9ccd-b39b97823953}}) | coverage counts and the full PBAF/PRC2 control output |
| [interaction_layers.py]({{!artifact:951b59b0-7837-48b8-98c1-ddb6c7b1d359}}) | the module: schema guard, study-bias control, ablation, subset test |
| [smoke_test_results.csv]({{!artifact:e24db9cb-157c-4d34-ba9a-7124cef6c01f}}) | 203 tested edges with delta_z, permutation P, BH q |
| [smoke_test_layer_ablation.csv]({{!artifact:a2a6e72b-fba6-4dd6-b604-f78fe892203d}}) | per-layer marginal contribution |
| [smoke_test_summary.json]({{!artifact:454d29b0-8ca5-402e-b69d-8352ce745e60}}) | every number quoted in §6, machine-readable |
| [build_interactions.py]({{!artifact:69c40fe6-f23c-4216-a9e2-554018d9c1a7}}) · [build_study_bias.py]({{!artifact:0c673862-6179-4ad5-8ad4-1f33be54580c}}) · [build_epigenetic_map.py]({{!artifact:5999510a-9162-4eb1-9a05-a763462bc4bc}}) · [smoke_test.py]({{!artifact:c6c8c9c6-b224-4704-8769-545fdff61c8a}}) | reproduction scripts, in run order |

---

## 1. Frozen interaction reference — `interactions_human.csv`

514,290 rows, one per `(gene_a, gene_b, evidence_type)`; 479,702 distinct gene pairs over
18,461 human gene symbols. Evidence types come from a **closed vocabulary** and are never
pooled into one undifferentiated interaction score.

| evidence_type | rows | source endpoint | what the row asserts |
|---|---:|---|---|
| shared_complex | 286,439 | `/complexes` | both proteins are annotated subunits of the same complex |
| physical_binding | 137,397 | `/interactions` (omnipath, pathwayextra, kinaseextra) | curated direct protein–protein signalling relation |
| tf_target | 62,404 | `/interactions` (collectri) | TF → target gene transcriptional regulation |
| phosphorylation | 20,164 | `/enzsub` | enzyme phosphorylates substrate (residue in `detail`) |
| ligand_receptor | 6,555 | `/interactions` (ligrecextra) | curated ligand → receptor pair |
| dephosphorylation | 539 | `/enzsub` | |
| cleavage | 284 | `/enzsub` | |
| acetylation | 256 | `/enzsub` | |
| ubiquitination | 75 | `/enzsub` | incl. poly-/mono-ubiquitination |
| methylation | 68 | `/enzsub` | incl. trimethylation |
| sumoylation | 47 | `/enzsub` | |
| other_ptm | 37 | `/enzsub` | carboxylation, hydroxylation, glycosylation, neddylation, … |
| deacetylation | 18 | `/enzsub` | |
| demethylation | 5 | `/enzsub` | |
| deubiquitination | 2 | `/enzsub` | |

A sixteenth value, `coexpression_only`, exists in the vocabulary but **never** appears in
this file: it is reserved for data-derived associations and carries `prior_source='none'`.

Per-edge columns: `is_directed` (227,851 directed rows), `is_stimulation`, `is_inhibition`,
`sources`, `n_sources`, `pmids`, `n_references` (229,244 rows carry ≥1 PMID),
`curation_effort`, `curation_effort_computed`, `detail` (modification, residue, complex
name), `n_merged`, `prior_source`, `retrieval_date`.

Spot check: `PDCD1–PTPN11` appears as two directed `physical_binding` rows (5 sources / 6
PMIDs and 3 sources / 4 PMIDs) plus one `shared_complex` row — the per-direction and
per-evidence-type separation is working as intended.

Wiring check against Chung et al. (a check that the implementation is wired correctly,
**not a score and not a milestone**): 303 human symbols in `chung_tf_reference.csv`, 294
appear in the edge table, 250 are CollecTRI regulators.

### Limitations of the reference
1. **`physical_binding` is a curation label, not an assay result.** OmniPath's
   literature-curated signalling network is overwhelmingly protein–protein, but it does
   not guarantee a binding experiment behind every record. Read it as "curated direct
   relation", not "co-crystallised".
2. **Complex pair expansion is capped at 25 members.** 753 of 52,086 complex records are
   larger and are excluded from pair expansion (47,077 used). Without the cap, 90-member
   aggregate records would manufacture thousands of spurious "shared complex" edges.
   Complex *membership* annotation in `epigenetic_complex_map.csv` uses all records.
3. **40,702 of 52,086 complex records have an empty `name` field.** They are keyed by
   component set. An earlier build keyed on `name`, which merged them into one
   pseudo-complex and drove the PBAF null hit rate to 0.97. Fixed; stated here because
   anyone re-deriving this from the raw endpoint will hit it.
4. **`shared_complex` and `physical_binding` overlap heavily.** Treat them as correlated
   layers; see the ablation caveat in §3.
5. **Self-loops and multi-protein entity rows are dropped.** OmniPath rows whose gene
   symbol is a `;`-joined complex are not expanded.
6. **TF→target is CollecTRI only.** DoRothEA levels and the `tf_target` dataset were not
   pulled. CollecTRI is signed and PMID-backed, and matches the copy already staged at
   `benchmarks/collectri_human.parquet`.
7. **`curation_effort` is computed, not supplied, for `/enzsub` and `/complexes`** (as the
   number of distinct `source:PMID` pairs). The `curation_effort_computed` flag marks those
   rows. `/interactions` rows carry OmniPath's own value.
8. **This is a human-proteome prior. It is not T-cell-specific, not CD8-specific and not
   tumour-specific.** No edge in this file is evidence about any T cell state.

---

## 2. Study-bias control — `protein_study_bias.csv`

18,461 genes × degree in each of the 15 evidence layers, plus
`degree_total_distinct_partners`, `n_distinct_pmids`, `n_distinct_sources`,
`sum_curation_effort`, and decile flags. The distribution is as skewed as expected: median
3 PMIDs and 27 partners per gene, but NFKB1 carries 15,520 PMIDs / 1,154 partners and RELA
14,873 / 1,213. Spearman(degree, PMIDs) = 0.569 across the proteome.

`interaction_layers.study_bias_report(ranked_genes, bias_table, universe=…)` returns, each
with its own permutation null:
- Spearman of rank position against partner degree and against PMID count;
- enrichment of the top of the ranking for the best-studied decile **of the universe the
  method could have ranked** (deciles are recomputed inside that universe, which matters a
  lot for a scorer restricted to e.g. 220 chromatin regulators);
- a blunt three-way `verdict` string.

Validation on two synthetic rankings over the full proteome (n_perm = 2,000):

| ranking | rho(rank, PMIDs) | P | top-decile fold | P | verdict |
|---|---:|---:|---:|---:|---|
| genes sorted by citation count | −1.000 | 5.0e-4 (floor) | 9.99× | 5.0e-4 (floor) | **STUDY-VOLUME BIAS DETECTED** |
| 200 genes drawn at random | +0.214 | 3.0e-3 | 0.50× | 0.88 | no detectable bias |

The random list's rho is nominally significant but has the wrong sign, which is why the
verdict rule requires rho < −0.3 **and** P < 0.05. The empirical-P floor is 1/(n_perm+1)
and is returned in the result dict; a reported 1e-4 at n_perm = 10,000 means "at the
floor", not "1e-4".

---

## 3. Layer ablation — `interaction_layers.layer_ablation`

Re-runs any `score_fn(edge_table) -> float | dict` with one evidence layer removed at a
time and reports the marginal contribution. Run on the step-6 smoke test
(`smoke_test_layer_ablation.csv`), scored on a **data-internal** metric — the number of
edges whose co-expression changes between TEX and TRM — not on recovery of any other
paper's gene list:

| removed layer | edges left | edges at P<0.05 | Δ | hit rate | Δ rate |
|---|---:|---:|---:|---:|---:|
| *(full model)* | 203 | 12 | — | 0.059 | — |
| physical_binding | 112 | 3 | **−9** | 0.027 | −0.032 |
| shared_complex | 164 | 9 | −3 | 0.055 | −0.004 |
| ligand_receptor | 201 | 12 | **0** | 0.060 | +0.001 |
| phosphorylation | 192 | 12 | **0** | 0.063 | +0.003 |
| tf_target | 143 | 12 | **0** | 0.084 | +0.025 |

"This layer added nothing" is reportable and was reported: `tf_target` contributed 60 of
the 203 testable edges and **zero** of the nominal hits, so removing it raises the hit rate
from 0.059 to 0.084 — it is pure multiplicity burden on this contrast. `ligand_receptor`
and `phosphorylation` likewise contributed nothing.

**Ablation caveat.** This is leave-one-layer-out, not a Shapley decomposition. Because
`shared_complex` and `physical_binding` overlap, a near-zero marginal contribution means
"redundant with the other layers", not "uninformative in isolation". The hit-rate column is
included so that losing edges is distinguishable from losing signal.

---

## 4. Exists-versus-changes — schema and test

`EDGE_SCHEMA_REQUIRED = (gene_a, gene_b, evidence_type, prior_source)`. `validate_edge_table`
raises if an edge has `prior_source='none'` with a prior evidence type, or claims
`coexpression_only` while naming a prior source — the pairing that stops a data-derived
association being written down as a curated interaction. With
`require_subset_test=True` it additionally demands `subset_a`, `subset_b`, `statistic`,
`statistic_name`, `null_model`, `n_perm`, `p_perm`, `n_replicates`, so no table can assert
subset specificity without carrying its own null.

`subset_specific_edge_test` takes prior edges and a per-donor × subset pseudobulk matrix
(log1p CP10K, groups < 20 cells dropped) and tests whether the two partners' transcripts
co-vary differently across donors in subset A than in subset B.
Statistic: `delta_z = atanh(r_A) − atanh(r_B)`, Spearman across donors.
Null: **paired donor label flip** — each donor's two pseudobulk vectors are swapped with
probability ½ and the whole statistic, ranks included, is recomputed. The same flip pattern
is used for every edge within a permutation, so cross-edge correlation structure is
preserved. Donor is the replicate; only donors with both subsets are used. Two-sided
empirical P with the +1 correction, then BH across the edges tested.

What a significant row licenses: *"this prior edge of type T shows a change in transcript
co-expression between A and B; it is a perturbation hypothesis."* What it does not
license: any statement that the interaction itself differs. Confounds that produce the same
signal are listed in the function docstring (sub-state composition inside a subset, a shared
upstream regulator, depth-driven detection differences, donor coverage).

---

## 5. Epigenetic interaction map — `epigenetic_complex_map.csv`

Universe: `baxter_epi_reference.csv` (sha256 `6ac09a96…`), **226 screen rows, 223 of them
mapped to a human symbol, 220 unique symbols** after splitting the one multi-symbol entry.
Those three numbers are different quantities and are kept separate here so they cannot be
conflated: rows ≠ mapped entries ≠ unique symbols.

> **Resolved (was a 218-vs-220 discrepancy).** The first build of this map read a stale
> copy of the file from the data folder (sha256 `82bf44e4…`, 224 mapped / 218 unique). The
> corrected table had been pushed to the repo but not re-saved to the data folder; it has
> since been replaced (sha256 `6ac09a96…`). Three defects were fixed between the two
> versions: misaligned Ensembl orthologs (Chd7 carried CHD3's id, Mbd5 carried MECP2's,
> likewise Chd5), so **CHD7, MBD5 and CHD5 were absent from the first map and are present
> now**; a wrong typo correction mapping Cebbp to CREBBP, which cannot be right because
> Crebbp is a separate screen entry — Cebbp is now unmapped and flagged AMBIGUOUS, which
> is why the mapped count falls 224 → 223 while the unique-symbol count rises 218 → 220;
> and a
> new `duplicate_screen_entry` column flagging the four synonym pairs entered twice
> (Kat2b/Pcaf, Gcn5/Kat2a, Mll1/Kmt2a, Ash1l/Ash1L), 8 rows. Everything in this section is
> rebuilt against the corrected 220-symbol universe. CREBBP's 634 rows are unchanged,
> because CREBBP enters the universe legitimately through its own `Crebbp` entry — the
> correction removed a duplicate route to the gene, not the gene. GET1, which the stale
> file contributed through the unresolved truncated symbol, is no longer in the universe.

Coverage:
- **217 of 220** have ≥1 complex annotation; **3 have none**: PRDM7, PRDM8, PWWP3B.
- **218 of 220** have ≥1 OmniPath edge of any type; **2 have none**: PRDM7, PWWP3B.
- All 8 chronic-selective hits (ARID2, BRD7, CARM1, JARID2, KDM2A, KDM6A, KMT2B, PBRM1)
  have complex annotation. They account for 787 of the map's rows.

25,390 rows, one per `(regulator, partner, evidence_type)`, each carrying `prior_source`,
direction, `sources`, `n_references`, `curation_effort`, `regulator_complex_ids` and
`shared_complex_ids` (short stable IDs resolved through the companion
`complex_definitions.csv`, 3,646 complexes, which carries each complex's name, members,
member count, sources and references), and flags for whether the partner is a CollecTRI
regulator (TF universe = 1,201) or itself a screened regulator. 7,055 rows are edges to TFs, over 823 distinct TF
partners. By type: shared_complex 15,781; physical_binding 4,646; tf_target 4,136;
phosphorylation 627; acetylation 89; methylation 65; deacetylation 20; dephosphorylation 9;
sumoylation 4; other_ptm 4; demethylation 4; cleavage 3; ligand_receptor 2.

### Pre-registered positive controls

Statistic: does at least one annotated complex contain **all** members of the set?
Two nulls, 10,000 draws each — `proteome` (any human gene with a complex annotation,
n = 13,976-scale pool) tests whether the complex layer works at all; `chromatin` (the 217
annotated screened regulators) tests whether recovery is specific among proteins that sit
in overlapping complexes by construction. Each is also run with complexes capped at ≤25
members, matching the edge table's expansion cap.

| control | shared complexes | capped (≤25) | P proteome | P chromatin | P chromatin, capped | verdict |
|---|---:|---:|---:|---:|---:|---|
| **PBAF** (ARID2, PBRM1, BRD7) | 11 | 6 | 1.0e-4 (floor) | 4.8e-3 | 2.8e-3 | **PASS** |
| **PRC2** (EZH2, SUZ12, EED, JARID2) | 17 | 15 | 1.0e-4 (floor) | 6.0e-4 | 4.0e-4 | **PASS** |
| PRC2 core without JARID2 | 35 | 33 | 1.0e-4 (floor) | 4.8e-3 | 3.0e-3 | PASS |

The controls were re-run from scratch on the corrected universe. Both still **PASS** under
all four nulls, the recovered complex counts are identical (PBAF 11/6, PRC2 17/15), and only
the chromatin null hit rates move, in the fourth decimal. Adding CHD7, MBD5 and CHD5 to the
null pool did not change the conclusion.

PBAF comes out as one complex, named: *Polybromo-associated SWI/SNF ATP-dependent chromatin
remodeling complex (ACTL6A variant)*, *Fl-BAF45*, *SWI/SNF ACTL6B variant* among the six
size-capped records. PRC2 recovers *ESC/E(Z) complex*, *Polycomb repressive complex 2.2
(EZH2-RBBP4 and EZH2-RBBP7 variants)* and others. Both survive the size cap, so neither
result rests on a large aggregate record. Against the chromatin null the hit rates are
0.0027 (PBAF, capped) and 0.0003 (PRC2, capped) — i.e. three or four randomly chosen
chromatin regulators almost never share a complex, so the recovery is specific and not an
artefact of chromatin proteins being complex-rich.

Baxter's screen is **functional perturbation data**: PBAF is a positive control for the
method here, not a discovery target.

---

## 6. Smoke test on real data — `smoke_test_results.csv`

Substrate: `GSE156728_CD8T_development.h5ad` (Zheng 2021), 78,495 CD8 cells × 24,148 genes,
29 donors, 6 tumour types, raw integer counts. TEX = c11–c14, TRM = c10, exactly as
`stage3_reference/METHODS.md`. Panel: PDCD1, HAVCR2, LAG3, TIGIT, CTLA4, ENTPD1, CD101,
CD38, TNFRSF9, CXCR6, CX3CR1, IL7R, TOX. **Every one of the 13 has ≥1 prior edge.**

Zheng's cluster labels are used here only as a grouping to exercise the machinery end to
end. This is a plumbing test, not a scoring run, and nothing in it requires or rewards
agreement with Zheng's annotation. It is run on Zheng rather than Januszyk because the
published Januszyk CD8 labels are CD8_GZMB, CD8_GZMK and CD8_ISG15 only — no TEX and no TRM
class, so this contrast cannot be formed on them.

### The bound

| | prior edges touching the panel |
|---|---:|
| in the frozen reference | **664** (physical_binding 323, tf_target 183, shared_complex 121, ligand_receptor 24, phosphorylation 13) |
| both partners present in the expression matrix (311 distinct genes) | 468 |
| **both partners detected (≥5% of cells, in BOTH states) → testable** | **203 (30.6%)** |
| at ≥1% detection | 270 (40.7%) |
| at ≥10% detection | 151 (22.7%) |

**203 of 664 is the ceiling on everything downstream.** Any statement about "the signalling
interactome of TEX" from this substrate is a statement about 203 edges among 153 detected
genes, and 69% of the prior neighbourhood of the inhibitory-receptor panel is simply
invisible at this depth.

### Result

27 of 29 donors have ≥20 cells in both TEX and TRM; 9,490 TEX and 13,947 TRM cells enter the
pseudobulk. Of 203 edges tested with 2,000 permutations: **12 at P<0.05, 0 at q<0.10** (BH).
Twelve of 203 is 5.9% against 5% expected by chance, so **the 12 are not distinguishable
from the null and nothing here is a finding.** The largest nominal effects — LAG3 with HLA
class II (DRB1, DQB1, DPA1, DPB1), PDCD1 with PTPN6 and CSK, IL7R with LCK — are reported in
the CSV with their q-values, and all q = 0.48–0.59.

Power bound: with 27 paired donors, SE(delta_z) = 0.289, so 80% power at two-sided α = 0.05
requires |delta_z| ≥ 0.81 — a correlation moving from ~0 to ~0.67. **Real changes smaller
than that are invisible in this design**, so the null result bounds effect size, it does not
exclude subset-specific regulation.

Study-bias control on the smoke test's own ranking (136 partners ranked, universe = the 136
tested partners, 10,000 permutations): rho(rank, degree) = −0.089 (P = 0.31), rho(rank,
PMIDs) = −0.198 (P = 0.020), top-14 enrichment for the best-studied decile 0.70× (P = 0.80).
Verdict: **no detectable study-volume bias**. Note this is the easy case — the ranking has
no signal in it to be biased.

---

## 7. Scope changes made under the Dec-3 steering amendment

- **CD8 only.** The smoke test is CD8. The staged GSE156728 development and validation
  splits contain **0 CD4 cells**, so CD4/other-T coverage of this infrastructure is zero
  cells and zero clusters; no CD4 reference was staged or built. `subset_specific_edge_test`
  is label-agnostic and would run unchanged on a CD4 matrix if one were ever staged. The
  interaction reference itself is proteome-wide and loses nothing by the CD8 restriction.
- **Chung demoted.** Chung's TF list is used in exactly one place — the one-line wiring
  check in §1 — and nowhere as a score. The layer-ablation demonstration was deliberately
  scored on a data-internal metric (edges whose co-expression changes between states)
  rather than on recovery of Chung's TEXterm TFs.
- **No Perturb-seq framing.** Dropped; the downstream readouts belong to the NALM-6
  repeated-antigen and BxPC-3 organoid co-cultures.
- **No external-label agreement requirement.** Zheng's clusters are used as a grouping, not
  as ground truth, and no metric in this deliverable rewards agreeing with them.

## 8. What this infrastructure still cannot do

1. It cannot tell you that an interaction changed. Only that two transcripts' covariation
   changed. Every downstream card must carry that distinction.
2. It cannot see anything about the 69% of prior edges whose partners are undetected.
3. It has no accessibility, proteomic or phospho layer. The PTM evidence types are
   *priors about which enzyme can modify which substrate*, with no measurement of whether
   it happened in these cells.
4. It cannot distinguish a real subset-specific change from sub-state composition
   differences inside TEX or TRM, from a shared upstream driver, or from depth-driven
   detection differences. The paired-donor null removes donor and depth-per-donor effects,
   not these.
5. 27 donors is the power ceiling on this contrast (§6).
6. The study-bias control detects bias in a *ranking*. It does not correct for it, and it
   cannot detect bias in a method that never produces a ranked gene list.
