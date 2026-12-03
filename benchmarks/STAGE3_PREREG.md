# Stage 3 pre-registration — TF and receptor programme discovery

Status: DRAFT, frozen before Dec 7 2026.
Scorer version: 3.0 (to be sha256-pinned in `FROZEN.sha256` at freeze time).

## 1. Purpose

Stage 2 asks agents to annotate pan-cancer T cells. Stage 3 asks what the
annotation is *for*: given a state labelling, infer which transcription factors
and chromatin regulators are selectively active in which populations, which
regulators co-regulate shared target sets, and which regulate the
inhibitory/costimulatory receptor panel.

**Januszyk 2026 is the substrate and the evidence base.** Advancement is decided
on the Januszyk-internal criteria J1-J5 in section 5, scored by
`benchmarks/score3_januszyk.py`. No result has to reproduce any external
reference list to advance.

**The analyst chooses the comparison.** There is no pre-registered contrast. Any
populations in the adopted annotation may be compared, provided the choice is
justified in `analyst_supplied` before analysis: which populations, and what the
comparator rules out. An effector-like exhausted candidate against conventional
cytotoxic effectors tests whether it is only capturing cytotoxicity; against
progenitor- and terminally exhausted cells it tests what distinguishes it within
exhaustion. Those are different questions needing different comparators.
Residency may overlap an exhaustion state and the two are not exclusive.

Chung et al. 2026 (Nature 651:1077, doi 10.1038/s41586-025-09989-7) did the
mouse version with the Taiji multi-omics pipeline and validated it with in vivo
Perturb-seq. It is used here in two bounded roles: as a **methodological
starting point** for the statistical scaffold (section 2), and as an **optional
calibration** (section 5b) runnable only where a comparison happens to contain a
TEXterm-like and a TRM-like population. It is not the ground truth for
advancement, and its criteria are NOT APPLICABLE wherever that pair is absent.

## 2. Why this is not a literal Taiji reproduction

Taiji edge weights combine TF motif binding affinity at ATAC-seq peak summits,
chromatin accessibility, and TF/target expression. In Chung's mouse atlas, 695 TFs
qualified by having motifs centred on ATAC summits.

The Januszyk 2026 atlas is scRNA-seq only. There is no accessibility layer, so
Taiji cannot be run on it. Chung's own human arm does not resolve this for us:
four of the six paired scRNA+scATAC human cancer datasets are deposited under
`EGAS00001006141` at the European Genome-phenome Archive, which is controlled
access and requires data-access-committee approval. The hackathon is restricted
to published, open data, so those are out of scope.

What transfers is the **statistical scaffold**, which is independent of how TF
activity is obtained. Everything downstream of Taiji operates on two objects:

- `A`: a TF x sample activity matrix
- `W`: a TF -> target edge-weight matrix

Both can be produced from scRNA alone. The reference implementation uses SCENIC
(co-expression modules pruned by cisTarget motif enrichment), with personalised
PageRank over the resulting regulon network so that `A` is structurally analogous
to Taiji's PageRank score rather than merely a module score.

## 3. Reference baseline

A frozen reference pipeline is published alongside the three Stage 2 baselines.
Agents must beat or extend it. It is a baseline, not a solution: the receptor
layer (criterion C6) is deliberately left unimplemented.

## 4. Calibration reference (not the advancement ground truth)

Used only by the optional Chung calibration in section 5b. Advancement never
consults this table.


`reference/chung_tf_reference.csv` — 309 TFs from Chung Supplementary Tables 2, 3,
4 and 5, with human orthologs resolved via Ensembl Compara (direct HGNC symbol
lookup where Compara returned no one-to-one call).

| group | n | human-mapped |
|---|---|---|
| single-state TFs (Fig 1d, exclusive across all 9 states) | 136 | 134 |
| multi-state TFs (Fig 1e) | 173 | 172 |
| TEXterm single-taskers (Fig 1f, TEXterm-vs-TRM test) | 34 | 34 |
| TRM single-taskers (Fig 1g) | 20 | 20 |
| TEXterm/TRM multi-taskers (Fig 1h) | 30 | 30 |
| Perturb-seq Clone-13 library | 19 | 19 |

Single-state TFs per state: TEXprog 19, MP 18, TRM 17, TE 15, TCM 15, Naive 14,
TEXeff 13, TEM 13, TEXterm 12.

Note the two different TEXterm counts. Fig 1d's 12 are TFs exclusive to TEXterm
across all nine states; Fig 1f's 34 come from the second-round TEXterm-vs-TRM
test. They are different analyses and must not be conflated when scoring.

### Ortholog hazard

Naive uppercasing of mouse symbols misses **40 of 306 mapped genes (13%)**,
including seven that matter directly: Zfp324 -> ZNF324/ZNF324B, Zfp143 -> ZNF143,
Zfp410 -> ZNF410, Zfp523 -> **ZNF76**, Zfp692 -> ZNF692, Zfp768 -> ZNF768,
Zfp341 -> ZNF341. Three (Zfp300, Zscan26, Zscan4f) have no human ortholog;
these are rodent-expanded zinc-finger families and are excluded from denominators.
Methods must use the supplied mapping column, not a string transform.

## 5. Pre-registered criteria

### 5a. Advancement criteria — Januszyk-internal, primary

These decide whether a result advances. They are scored by
`benchmarks/score3_januszyk.py` against `benchmarks/stage3_thresholds.csv`, which
carries a written rationale for every threshold value. All five are in
`NA_FORBIDDEN`: marking one NOT APPLICABLE raises, because absent evidence for
them is a failure, not an exemption.

**J1 — Cross-tumour-type reproducibility.** The call is made in more than half
the groups of at least `min_tumour_types` (3) tumour types.

**J2 — Cross-donor and cross-study recurrence.** Survives donor resampling
(>= `min_donors`, 5) and recurs across at least `min_studies` (2). A submission
with one study reports study-level reproducibility as not assessed, which fails
J2 rather than passing it silently.

**J3 — Defining-gene dropout.** The effect keeps at least half its size, with the
same sign, when the genes that *defined* the population are removed. Below that
the candidate is a restatement of the subset definition.

**J4 — Study-bias control.** The call is independent of study volume. Measured
precedent for why this is not a formality: in the supervisor exercise a
two-group partition carried more information about donor (AMI 0.151) and tumour
type (0.145) than about any published label (0.036).

**J5 — Annotation stability.** The call survives at least
`min_annotation_variants` (2) independent annotations. A regulatory call that
survives only the annotation it was discovered under is an artefact of that
annotation.

**Replication standard matches the claim.** A pan-cancer claim needs
cross-cancer support; a cancer-specific claim is tested in independent cohorts
of that cancer and is not penalised for failing to generalise beyond it.

**Population confidence and mechanism confidence are scored separately.** A
well-replicated population carrying a speculative partner is a reportable
combination, not a failure.

### 5a-bis. What the submission tables count — not a matter of taste

J1-J5 are the advancement criteria, so their units cannot be left to each worker. Two submissions
making different reasonable choices produce J-scores that cannot be compared.

**`reproducibility.csv`** — one row per `(candidate, group_type, group)`. `group_type` is one of
`tumour_type`, `donor`, `study`, `sample`.
- **`n_total` = the number of replication units of that group_type's finest available level inside
  the group** — for a paired design, the paired samples in that group.
- **`n_called` = how many of those `n_total` units show the effect with the overall sign.**
- **`n_cells` is descriptive only** and is never a denominator; the scorer does not use it for J1
  or J2. A per-cell count is not a replication count.
- **Each group appears once.** If one donor or study contributed through several contrasts,
  aggregate them into a single row before scoring — the scorer raises on a repeated group, because
  two rows for one patient inflate independent replication and make `n_called` ambiguous.
- **Where the atlas has no donor column**, say so and use `sample` as a declared proxy. Report it
  as an upper bound on independent donors: if any patient contributed more than one sample, the
  true donor count is lower and the staged data cannot rule that out.

**`study_bias_control.csv`** — the null must match the design. For an unpaired comparison, permute
study labels. **For a within-sample paired design, permuting study labels leaves every paired delta
untouched**, so the statistic barely moves and a real effect fails for the wrong reason; use the
paired label-flip null that holds donor and study fixed. State which null you ran. The column names
describe a study-label permutation; the criterion is "the call is independent of study volume", and
the latter governs.

**`defining_gene_dropout.csv` (J3)** — J3 asks whether the candidate is a restatement of the subset
definition. That is a real test for a module-, regulon- or signature-based statistic, where the
defining genes are inside the statistic. **For a per-gene statistic — a single TF's own expression
— removing other genes changes nothing, and a retained fraction near 1.0 is a trivial pass, not
evidence.** When your statistic is per-gene, say so and report instead the test that carries the
same meaning: that the candidate separates the populations after the defining genes are removed
*from the population definition itself*, i.e. re-derive the populations without them and re-measure.
A J3 pass whose retention is ~1.000 on a per-gene statistic must be labelled as uninformative in
the report.

### 5b. Chung calibration — optional, non-gating

Runnable **only** where the chosen comparison contains a TEXterm-like and a
TRM-like population. Where it does not, these are marked NOT APPLICABLE
(`NA_ELIGIBLE`), which is a recorded status costing nothing. **A comparison may
not be reshaped to make the calibration runnable.** Scored by
`benchmarks/score3.py`, which is now a wiring check, not a gate:
`stage3_gate.py` reaches it only inside `chung_diagnostic()`.

**C1 — Conservation recovery.** Fraction of Chung's 34 TEXterm single-taskers
called TEX-selective in human; their own human result was 19/34 by activity,
24/34 by expression. Reported as recall with a bootstrap CI.

**C3 — TEXterm/TRM discrimination.** AUROC separating the 34 TEXterm
single-taskers from the 20 TRM single-taskers on the method's selectivity
statistic.

### 5c. Method criteria — apply to every submission

**C2 — Null control.** The identical procedure on state-permuted labels must not
exceed chance, with >= `min_permutations` (100) permutations. The rule is a
**one-sided empirical permutation test**: with `r` the observed statistic and `N`
null values,

    p = (#{null >= r} + 1) / (N + 1)

C2 scores 1 if `p < 0.05`, else 0, and **the statistic it guards is voided (set
to 0) when `p >= 0.05`**. This applies to J-criteria and C-criteria alike; no
result of any kind is interpretable without it.

> Corrected 2026-12-03. An earlier draft voided C1 when "the null recall is within
> the CI of the real recall". That rule is defective: when real recall is low the
> bootstrap CI's lower bound is 0, so *any* null satisfies the condition and C1 is
> zeroed mechanically, independent of evidence. The reference pipeline run surfaced
> exactly this case - real recall 0.088 against a null mean of 0.0024, which the
> permutation test passes at p = 0.0099 while the old CI wording would have zeroed
> it. `score3.py` always implemented the permutation test above; only this prose
> was wrong. The permutation test is authoritative.

**C6 — Regulator -> receptor edges.** Signed, high-confidence regulatory edges
onto the receptor panel below, precision assessed against CollecTRI prior edges
as a weak positive control. Not implemented in the reference baseline. No
dataset here carries protein or ADT, so this is regulator -> receptor
**transcript** throughout.

**C9 — Coverage reported before any absence is interpreted.** Per evidence source, the
eligible -> evaluable -> recovered funnel (`interaction_layers.coverage_funnel`), plus
calibration against known positives where feasible. Every exported edge carries a
`coverage_status` from `interaction_layers.COVERAGE_STATUS`, which separates "the resource
does not cover this relationship" (`NOT_COVERED`), "this assay cannot test the claim"
(`NOT_EVALUABLE` -- e.g. scRNA cannot see a transport protein change a TF's nuclear
localisation), "tested, no difference detected" (`EVALUATED_NO_DIFFERENCE`) and "independent
evidence argues against it" (`EVIDENCE_AGAINST`). Shortlisted interactions trace to the
original experiment with what was measured and in which cell type; two databases citing one
experiment count once. **C9 is diagnostic and does NOT gate advancement** -- a novel finding
in a poorly covered corner still advances, carrying its coverage honestly.

**C7 — Ranked, actionable shortlist.** A short ranked list with state
selectivity, and a predicted direction **only where the evidence supports one**.
Written for the assays that exist in this lab — a NALM-6 repeated-antigen
co-culture and a BxPC-3 tumour organoid co-culture, read out by flow, 10x Flex,
Perturb-seq or cell counts. A purely transcriptional prediction is fully
testable and is not a lesser candidate. Schema and gate rules are on card s3-07.

**C8 — Method extension, evaluated.** Scoring regulons and overlaying known
protein interactions satisfies the letter of a "regulatory map" assignment and
misses the question. A submission proposing a method extension must state what
it predicts before running it, compare it against a simple baseline on the same
data (`benchmarks/stage3_baselines.csv`; `expression_z` at composite 0.487 is
the one to beat and it is cheap), and **ablate its own added layer** with
`interaction_layers.layer_ablation`. The reported answer is whether the added
interaction layer **helped, hurt, or made no measurable difference** to
candidate ranking on independent evidence. **A credible negative is a full
result and is accepted**; an uninterpretable one is not. Measured precedent:
removing the `tf_target` layer *raised* the reference hit rate from 0.059 to
0.084, because that layer contributed 60 testable edges and zero hits. Note that
leave-one-layer-out is not a Shapley decomposition — `shared_complex` and
`physical_binding` overlap, so a near-zero marginal contribution means
"redundant with the other layers", not "uninformative in isolation".

### Receptor panel (frozen)

- inhibitory: PDCD1, HAVCR2, LAG3, TIGIT, CTLA4, BTLA, CD160, CD244, VSIR
- terminal / ectoenzyme: ENTPD1, NT5E, CD101, CD38
- costimulatory: TNFRSF9, TNFRSF18, TNFRSF4, ICOS, CD28
- trafficking / residency: CXCR6, CX3CR1, CCR7, SELL, S1PR1, ITGAE, ITGA1
- cytokine: IL7R, IL2RB, IL21R, IL10RA, TGFBR2

## 6. What counts as a discovery

A regulator, or a regulator -> receptor edge, that passes **C2 and all five of
J1-J5**. Novelty relative to `chung_tf_reference.csv` is reported as an
annotation on the output, not as an entry condition: a candidate that happens to
appear on Chung's list is not disqualified, and one absent from it gains nothing
automatically. Discoveries are reported with the comparison they came from, the
states they distinguish, separate population and mechanism confidence, and a
predicted direction only where the evidence supports one.

## 7. Known limitations, stated in advance

- **ZSCAN20 has no known binding motif.** Any motif-dependent method, the SCENIC
  reference baseline included, is structurally incapable of recovering it. It is
  retained in the optional-calibration C1 denominator deliberately: the ceiling
  is 33/34, not 34/34, and a method that reports this blind spot unprompted is
  doing the right thing. The same blindness is structural, not incidental: of
  220 unique human symbols from the Baxter epigenetic screen only 50 are in the
  SCENIC TF universe and 10 obtain a regulon, and **none of the 8
  chronic-selective hits does** - ARID2, PBRM1 and BRD7 have no motif entry at
  all. Motif-based regulon methods cannot see the chromatin layer.
- No accessibility layer, so regulon membership rests on motif enrichment over
  co-expression rather than observed binding.
- Chung's human expression conservation used GSE156728 (Zheng 2021), which is
  already a Stage 2 benchmark dataset. Running C1 there is reproduction, not
  discovery. Januszyk is the novel substrate.
- Activity inferred per state from pseudobulk inherits every error in the Stage 2
  annotation. Stage 3 scores are conditional on the labelling used and must be
  reported alongside the Stage 2 score of that labelling.

## 8. Implementation notes (verified on this machine, Dec 2 2026)

Measured end-to-end on GSE156728 development split. Each item below was hit and
resolved during a smoke test; they are recorded so nobody rediscovers them on
the day.

1. **pySCENIC 0.12.1 (last PyPI release, 2022) is not numpy>=1.24 compatible.**
   It references `np.object`, removed in numpy 1.24. A shim that restores the
   removed builtin aliases before importing pyscenic is required; with it, all
   of `pyscenic.utils`, `pyscenic.prune`, `pyscenic.aucell` and `ctxcore` import
   cleanly on numpy 1.26.4.
2. **`ctxcore` needs `pkg_resources`**, so setuptools must be <81.
3. **Dask `distributed` cannot run in this sandbox.** Binding any socket, even
   `127.0.0.1:0`, raises `PermissionError`. This breaks `arboreto.algo.grnboost2`
   outright (it always builds a `LocalCluster`) and breaks `prune2df`'s default
   `dask_multiprocessing` backend. Workarounds, both verified:
   - GRN inference: `grnboost_local.py` calls arboreto's own
     `infer_partial_network` worker with `SGBM_KWARGS` over joblib processes.
   - Pruning: pass `client_or_address="custom_multiprocessing"` to `prune2df`.
4. **`df2regulons` stalls.** On 2,350 pruned rows it ran >35 min without
   completing and was abandoned. Regulons are instead assembled directly from
   the pruned enrichment table, which is indexed by `(TF, MotifID)` and carries
   `TargetGenes` as `(gene, weight)` pairs: union the targets per TF, take the
   max weight across motifs, drop self-edges, keep regulons with >=10 targets.
   This is a deviation from stock pySCENIC and is declared as such.
5. **`prune2df` output cannot be written to parquet** — its `Context` column
   holds frozensets. Use pickle.

Timings (14 cores, 5,000 cells x 2,420 genes, 1,087 TFs): GRNBoost2 61 s,
module building 2 s, `prune2df` 35 s, AUCell 2 s. GRNBoost2 scales roughly
linearly in cells (2,000 cells 31 s; 5,000 cells 74 s), so the full 78,495-cell
development split is on the order of 20 min at this gene count. Compute is not
the constraint.

### Gene filtering must not drop the ground truth

In the smoke test **ZSCAN20 was absent from the expression matrix entirely**,
removed by the `min_cells` and HVG filters before SCENIC ran. So it fails the
C1 denominator for two independent reasons: no known motif, and expression too
sparse to survive routine filtering. Any pipeline must union the Chung
reference TFs into the retained gene set explicitly rather than relying on HVG
selection, and must report which ground-truth TFs were filtered out before
inference began.

Smoke-test yield at this subsample size: 104 regulons, covering 66 of the 207
Chung reference TFs present in the matrix, including 7 TEXterm single-taskers
(CEBPB, EOMES, FOXJ2, JUND, KLF9, NFATC1, TFDP1) and 7 TRM single-taskers
(ATF3, ATF4, FOSB, FOSL2, JUNB, KLF6, REL). These counts are a floor, not the
expected full-run yield — the smoke test used 5,000 of 78,495 cells and 2,420
of 10,643 genes.

## 9. Reference baseline results (frozen 2026-12-03)

Four baselines now exist. The first three come from `make_stage3_baselines.py`
and are scored by `score3.py`; the fourth is the full SCENIC reference pipeline
(`stage3_reference_pipeline.py`). All on the GSE156728 development split.

| baseline | C1 recall | Chung pairwise | C2 | C3 AUROC | composite |
|---|---|---|---|---|---|
| prior_random | voided by own null | 19/34 | fail p=0.50 | 0.519 | 0.104 |
| marker_prior (CollecTRI ULM) | voided by own null | 8/34 | fail p=0.059 | 0.448 | 0.090 |
| **expression_z** | **15/34 = 0.441** | **24/34** | pass p=0.005 | 0.756 | **0.487** |
| scenic_reference (full pipeline) | 3/34 = 0.088 | not computed | pass p=0.0099 | 0.559 | see results json |

### The finding that matters

**The simple method beats the sophisticated one, decisively.** Mean expression
per state, z-scored across states — Chung's own Fig 5g procedure, about ten lines
of code — recovers 15 of 34 TEXterm single-taskers. The full SCENIC pipeline,
after ~2.9 h of GRNBoost2, motif pruning and AUCell, recovers 3: BATF, EOMES, IRF8.

The cause is coverage, not ranking. Only **11 of 34** TEXterm single-taskers get a
regulon at all, so the SCENIC route's ceiling is 11/34 before any statistics run,
and 2 of those 11 (JUND, NFE2L1) are then absorbed into the universal-TF set. Six
of the 20 TRM single-taskers (ATF3, FOSB, FOSL2, JUNB, KLF6, REL) are likewise
flagged universal. Motif-based regulon construction simply loses most of the
reference TFs.

This is the right result to hand agents on the day: a strong, cheap baseline to
beat, and a clear diagnosis of where the expensive method fails. An agent that
fixes regulon coverage — or abandons regulons for a better activity estimator —
has something real.

### Where the reference pipeline departs from Chung

- **GRN on a subsample.** 25,178 of 74,145 cells (GSE156728); 12,000 of 71,291
  (Januszyk). GRNBoost2 took 8,322 s even so.
- **Chung's regulatee filter does not transfer.** Their `sd > 1` cutoff keeps
  exactly **1** regulatee here, because SCENIC edge weights live on a different
  scale from Taiji's. An adaptive cutoff (0.118) was used instead.
- **The TF-TF null is not clean.** At the alpha giving Chung's ~15% density
  (0.03, density 0.149, 2,446 edges) the shuffled null still yields **459 edges**
  — 18.8% of the real count, where Chung reported zero. Zero null edges needs
  alpha 0.08. Any TF-TF claim from this baseline carries that false-discovery rate.
- **8 Leiden communities**, not Chung's 5, at the same resolution 0.9.
- C6 (TF -> receptor) is deliberately minimal: 40 edges, 33 at p<0.05, 25 TFs.

### Januszyk: C1 and C3 are NOT ASSESSABLE

The published Januszyk CD8 labels are `CD8_GZMB`, `CD8_GZMK`, `CD8_ISG15`. There
is no TEX class and no TRM class, so the TEXterm-vs-TRM contrast that C1 and C3
are defined on cannot be formed. The pipeline runs end to end on 354,533
development cells and produces 219 regulons, 3,062 TF-TF edges and 44 TF-receptor
edges — but **any C1 or C3 number for Januszyk would be fabricated**, and none is
reported. A surrogate contrast was computed and is labelled in the results JSON
as `secondary_surrogate_contrast_NOT_a_C1_or_C3_score`.

This is the quantitative statement of why Stage 2 gates Stage 3: the primary
substrate cannot support the primary analysis until it is re-annotated.

## 10. The atlas's own state set is the substrate, not a degraded one

A tumour atlas is not an LCMV time course. Chung's nine mouse states came from
sorted populations in a controlled infection. A human tumour atlas contains
whatever its authors clustered, and that set is **the substrate**, not a
deficient version of someone else's. There is no penalty for the absence of any
externally defined state, and nothing here should be read as a state set that
fell short.

The rule:

- **J1-J5 and the epigenetic criteria in section 11 need only the populations
  the substrate supports.** They are the advancement criteria, they are
  assessable on any annotation, and they carry the result.
- **The optional C1/C3 calibration requires a TEXterm-like and a TRM-like
  population**, because it is defined on Chung's contrast. Where the comparison
  has no such pair, those criteria are `NOT APPLICABLE` with the available label
  set named. They are never estimated from a surrogate contrast, and a surrogate
  number is never presented as a C1 or C3 score. NOT APPLICABLE skips a
  criterion; missing evidence fails one. The two are different statuses and the
  scorer treats them differently (`resolve_na()`).
- **Re-annotation may make the calibration runnable, but that is not a reason to
  re-annotate.** If a method resolves such a pair that the published labels did
  not, the calibration becomes available and the gain is attributable to the
  annotation. Reshaping a comparison *in order* to unlock the calibration is
  explicitly disallowed.

Worked example, from the frozen reference run. The Januszyk CD8 labels are
`CD8_GZMB`, `CD8_GZMK`, `CD8_ISG15` — no TEX class, no TRM class, and so no
Chung pair. The pipeline completed on 354,533 development cells and produced 219
regulons, 3,062 TF-TF edges and 44 TF-receptor edges, all of which stand and all
of which are eligible to advance on J1-J5. The calibration simply did not apply.
That is a property of the comparison, not a result about the run.

## 11. Epigenetic regulator criteria (E1-E3)

The TF literature on exhaustion is saturated. The chromatin side is not, and it
has something the TF side lacks here: a **functional** ground truth in the same
disease model Chung used.

`reference/baxter_epi_reference.csv` holds the in vivo CRISPR screen from
Baxter et al., *Immunity* 56:1320-1340 (2023), doi 10.1016/j.immuni.2023.05.008
(Wherry lab) - 226 epigenetic regulators scored in LCMV Armstrong (acute) and
Clone 13 (chronic) at days 8 and 15, 904 Z-scores. 223 of the 226 entries map to a human
ortholog via Ensembl Compara, and those collapse to **220 unique human symbols** -
the scoring universe - because the panel contains four synonym pairs entered
twice (Kat2b/Pcaf, Gcn5/Kat2a, Mll1/Kmt2a, Ash1l/Ash1L), flagged in
`duplicate_screen_entry`. Three are unmapped and left unmapped rather than
guessed: `Actr` (truncated), `Hgfl1` (not in mouse nomenclature) and `Cebbp`
(**not** Crebbp - Crebbp is a separate screen entry). One case variant is
corrected and flagged in `ortholog_evidence` (`Ss18I1`->Ss18l1 = SS18L1).

The Armstrong arm is the control for general fitness: `chronic_selective` means
Z >= 1 in Clone 13 and < 1 in Armstrong. Eight genes qualify at day 15 — ARID2,
PBRM1, BRD7, JARID2, KDM2A, KDM6A, KMT2B, CARM1 — and 61 are depleted (Z <= -2),
a set that includes broadly essential genes such as Rpa3, so depletion alone is
not evidence of an exhaustion-specific role.

**The table validates itself.** The paper's conclusion is that PBAF, not BAF,
governs the exhaustion-associated chromatin transition. All three PBAF-specific
subunits in the screen - ARID2, PBRM1, BRD7 - come out chronic-selective, and
ARID2 is rank 1 of 226.

### Why this is not a restatement of the TF criteria

Motif-based regulon inference is **structurally blind** to most of these genes.
Measured on the frozen reference run:

| | count | of 220 unique human symbols |
|---|---|---|
| in the SCENIC TF universe (`allTFs_hg38.txt`) | 50 | 23% |
| with a regulon in the reference run | 10 | 5% |
| **chronic-selective hits with a regulon** | **0 of 8** | **0%** |

ARID2, PBRM1 and BRD7 are not even in the motif TF universe. A method built on
motif-pruned regulons cannot recover the screen's answer no matter how well it is
tuned. E1-E3 therefore require a different kind of method - co-expression
modules, matrix factorisation, imputed activity, chromatin-complex priors - and
that is the point of including them.

### The criteria

Scored over the 220 unique human symbols as the universe, never over all
genes. A method is credited only for genes it actually scored; coverage is
reported alongside every value.

**E1 - Hit enrichment.** Hypergeometric enrichment of the 8 `chronic_selective`
genes among the method's exhaustion-selective calls, restricted to the screened
universe. Report the p-value, the fold enrichment and the overlap.

**E2 - Continuous concordance.** Spearman correlation between the method's
exhaustion-selectivity statistic and `delta_chronic_minus_acute_d15`, over the
screened genes it scores. This is the primary epigenetic criterion: it uses all
220 symbols, needs no threshold, and is not distorted by the small positive set.
Report with a permutation null over gene labels.

**E3 - Complex coherence.** Whether the method's modules or communities place
co-functional subunits together more than chance. The pre-registered positive
control is **PBAF (ARID2, PBRM1, BRD7)**: report whether they fall in one module,
with a permutation null over module assignments. PRC2 (EZH2, SUZ12, EED, JARID2)
is the pre-registered second test. Complex membership must be sourced - STRING or
CORUM via the available connectors - not asserted from memory.

### Limits, stated in advance

- The screen measures **abundance of knockout cells**, not expression. A gene can
  be functionally required and not differentially expressed, so E1/E2 concordance
  is expected to be modest; a weak correlation is not by itself a failed method.
- Mouse LCMV to human tumour is a double extrapolation: species and disease.
- 226 genes is a small, curated panel chosen by the original authors, not a
  genome-wide screen, so absence from the table is not evidence of no role.
- `Mll2` maps to human **KMT2B**, not "MLL2". Join on `target_human`; uppercasing
  mouse symbols breaks this and several others.
