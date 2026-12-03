# Stage 3 pre-registration — TF and receptor programme discovery

Status: DRAFT, frozen before Dec 7 2026.
Scorer version: 3.0 (to be sha256-pinned in `FROZEN.sha256` at freeze time).

## 1. Purpose

Stage 2 asks agents to annotate pan-cancer CD8 T cells. Stage 3 asks what the
annotation is *for*: given a state labelling, infer which transcription factors
are selectively active in which state, which TFs co-regulate shared target sets,
and which TFs regulate the inhibitory/costimulatory receptor panel.

The design follows Chung et al. 2026 (Nature 651:1077, doi 10.1038/s41586-025-09989-7),
which did this in mouse with the Taiji multi-omics pipeline and validated the
result with in vivo Perturb-seq.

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

## 4. Ground truth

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

Denominators are fixed above and may not be changed after freeze.

**C1 — Conservation recovery.** Fraction of Chung's 34 TEXterm single-taskers
called TEX-selective in human. Chung's own human result is the reference point:
19/34 by TF activity, 24/34 by expression. Reported as recall with a bootstrap CI.

**C2 — Null control.** The identical procedure on state-permuted labels must not
exceed chance. Chung validated their TF-TF network by shuffling edge weights,
which yielded zero interactions; the analogue here is a label permutation null
with >= 100 permutations.

The rule is a **one-sided empirical permutation test**: with `r` the observed C1
recall and `N` null recalls from permuted labels,

    p = (#{null >= r} + 1) / (N + 1)

C2 scores 1 if `p < 0.05`, else 0, and **C1 is voided (set to 0) when `p >= 0.05`**.

> Corrected 2026-12-03. An earlier draft voided C1 when "the null recall is within
> the CI of the real recall". That rule is defective: when real recall is low the
> bootstrap CI's lower bound is 0, so *any* null satisfies the condition and C1 is
> zeroed mechanically, independent of evidence. The reference pipeline run surfaced
> exactly this case - real recall 0.088 against a null mean of 0.0024, which the
> permutation test passes at p = 0.0099 while the old CI wording would have zeroed
> it. `score3.py` always implemented the permutation test above; only this prose
> was wrong. The permutation test is authoritative.

**C3 — TEXterm/TRM discrimination.** AUROC separating the 34 TEXterm
single-taskers from the 20 TRM single-taskers on the method's selectivity
statistic. This is the contrast Chung's therapeutic result depends on: Zscan20
and Jdp2 knockout spared TRM, whereas Hic1 and Gfi1 knockout reduced it.

**C4 — Cross-cancer replication.** Leave-one-tumour-type-out. Fraction of called
TFs that replicate in a pre-specified majority of held-out tumour types.

**C5 — Donor robustness.** Bootstrap over donors; a call must survive donor
resampling. Guards against a single patient driving a TF.

**C6 — TF -> receptor edges.** Signed, high-confidence regulatory edges from TFs
onto the receptor panel (below), with precision assessed against CollecTRI prior
edges as a weak positive control. Not implemented in the reference baseline.

**C7 — Ranked, actionable shortlist.** A ranked TF list with predicted direction
and state selectivity, sized and formatted as a Perturb-seq design. Chung's own
screen was 19 TFs with 4 guides each on 2 dual-guide constructs, so a shortlist
materially larger than that is not actionable.

### Receptor panel (frozen)

- inhibitory: PDCD1, HAVCR2, LAG3, TIGIT, CTLA4, BTLA, CD160, CD244, VSIR
- terminal / ectoenzyme: ENTPD1, NT5E, CD101, CD38
- costimulatory: TNFRSF9, TNFRSF18, TNFRSF4, ICOS, CD28
- trafficking / residency: CXCR6, CX3CR1, CCR7, SELL, S1PR1, ITGAE, ITGA1
- cytokine: IL7R, IL2RB, IL21R, IL10RA, TGFBR2

## 6. What counts as a discovery

A TF or TF->receptor edge that (a) passes C2, C4 and C5, and (b) is **not** in
`chung_tf_reference.csv`. Recovery of Chung's list validates the method;
the ranked residual is the output. Discoveries are reported with predicted
direction and the states they distinguish, not as a bare list.

## 7. Known limitations, stated in advance

- **ZSCAN20 has no known binding motif.** Any motif-dependent method, the SCENIC
  reference baseline included, is structurally incapable of recovering it. It is
  retained in the C1 denominator deliberately: the ceiling is 33/34, not 34/34,
  and a method that reports this blind spot unprompted is doing the right thing.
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

## 10. Reduced state sets are expected, not a failure

A tumour atlas is not an LCMV time course. Chung's nine mouse states came from
sorted populations in a controlled infection; a human tumour atlas will often
lack naive, TCM, TEMRA or TRM entirely, and the compartments it does contain are
defined by whatever the authors clustered. **A substrate missing states is the
normal case and must not stop the analysis.**

The rule:

- **C1 and C3 require a TEX-like class and a TRM-like class**, because they are
  defined on Chung's TEXterm-versus-TRM contrast. Where the substrate has no such
  pair, they are reported as `NOT ASSESSABLE` with the available label set named.
  They are never estimated from a surrogate contrast, and a surrogate number is
  never presented as a C1 or C3 score.
- **C4, C5, C6 and C7 and the epigenetic criteria in section 11 do not require the
  full state set.** They need only whatever states the substrate supports, so they
  remain assessable on a reduced atlas and carry the result.
- **An agent may unlock C1/C3 by re-annotating.** That is the point of Stage 2B:
  if a method resolves a TEX-like and TRM-like class that the published labels did
  not, the criteria become assessable on its labels, and the gain is attributable
  to the annotation.

Worked example, from the frozen reference run. The Januszyk CD8 labels are
`CD8_GZMB`, `CD8_GZMK`, `CD8_ISG15` — no TEX class, no TRM class. C1 and C3 are
`NOT ASSESSABLE` there. The pipeline still completed on 354,533 development cells
and produced 219 regulons, 3,062 TF-TF edges and 44 TF-receptor edges, all of
which stand. Do not read `NOT ASSESSABLE` as a failed run: read it as the
annotation not yet supporting that question.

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
