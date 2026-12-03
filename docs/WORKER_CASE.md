# WORKER_CASE — one complete Stage 3 cycle, card `s3-03` through export

Worker run, Dec 3 2026. Repo `brief-revision` @ 2564213. Env `tcell-campaign`.
Substrate: Januszyk 2026 human lymphoid, **development split only**, split joined on `(study, cancer)`
(206 rows; the join reproduced `obs.split` at agreement **1.000**). 354,533 CD8 development cells.

**Headline.** The biology survived every control I threw at it. The *card* did not: following
`s3-07`'s direction rule exactly makes the scorer refuse the submission (exit 1). Details in Part 5
and `CARD_FEEDBACK.md`.

---

## 1. The chosen comparison

**`cd8_tex_eff` (effector-like exhausted) vs `cd8_te_conv` (conventional cytotoxic effector)**, the
card's suggested pair. Neither is a published Januszyk label — deriving them was the work.

No Stage 2 annotation was adopted, so per the card's operating rules I used the **marker-score
baseline** and say so here. Derivation, on non-γδ CD8 development cells:

- a **cytotoxicity-high pool** = `cyt` module score ≥ q60 (GZMB, PRF1, GNLY, NKG7, KLRD1, FGFBP2, GZMH, KLRG1, FCGR3A, CST7);
- inside that pool, split on an **inhibitory-receptor module** (PDCD1, HAVCR2, LAG3, TIGIT, CTLA4, ENTPD1, LAYN, CXCL13, TNFRSF9, CD38, BTLA, CD160): top quintile → `cd8_tex_eff`, bottom quintile → `cd8_te_conv`;
- **27,669 cells each.** No TF enters either definition, so the TF calls in Part 3 are not circular by construction.

**What the comparator rules out.** Both arms come from the *same* cytotoxicity-high pool, so
cytotoxicity is held fixed by construction rather than adjusted for afterwards: mean `cyt` 0.863 vs
0.830 (Δ 0.033) while `exh` differs by 0.904. A difference between these arms cannot be "this is
just cytotoxic effectors".

**Hazards ruled out before interpreting.**

- **γδ contamination.** Applied the documented rule (`RECONSTRUCTION.md`: `TRDC>=2 & TRGC1+TRGC2>=1`)
  → **8,689 cells (2.45%)**, excluded before any scoring. The doc states 8,231; I reproduce it to
  +5.6%, not exactly, and flag the gap rather than hide it. *A looser reading — any γδ transcript —
  gives **134,016 cells (37.8%)**, 16× more. The rule does all the work and the card never restates it.*
- **Graph fragmentation.** My derivation builds **no kNN graph at all**, so the 7,404-component
  artefact cannot enter it. Positive check: GSE167036 (97.8% of that fragmentation) is **6.4%** of
  `cd8_tex_eff` against **21.8%** of CD8 development cells — the fragmentation-prone study is
  *depleted* in the population of interest, not driving it.

## 2. The supervisor's competing explanation — tested, not asserted

The strongest alternative: *this axis is donor and tumour-type composition plus stress, cycle and
depth, dressed as exhaustion.* The precedent on this data is specific — a two-group split carried
more information about donor (AMI 0.151) and tumour type (0.145) than about any published label
(0.036), with the axis dominated by HSPA1A, GAPDH, MKI67, STMN1, UBE2C.

**That precedent inverts here.** AMI of my split with: **published CD8 label 0.100** > sample 0.095 >
study 0.072 > cancer 0.065 > organ 0.054. The split carries *more* information about the published
biology than about which patient or study a cell came from.

| competing explanation | test | result |
|---|---|---|
| cell cycle | per-gene paired dz | MKI67 +0.55, STMN1 +0.42, UBE2C +0.18 — far below the receptor genes (+3.7 to +6.2) |
| stress / heat-shock | HSPA1A dz | **−0.54 — runs the wrong way**; stress is *higher* in the comparator arm |
| ambient / quality | nFeature, %mt | tex_eff is *higher* quality (1437 vs 1191 genes; 2.79% vs 4.24% mt) — a real confound, matched below |
| donor / tumour composition | paired design | every effect size is a **within-sample** paired delta over 110 samples, so donor, study and tumour type cancel by construction |
| plain cytotoxicity | matched pool | held fixed by the comparator (Δ `cyt` 0.033) |

**Depth + cell-cycle matched resampling** (1:1 within sample, nFeature decile × cycle tertile;
14,876 cells, 93 samples): TOX retains **0.89** of its effect, BATF 0.87, PRDM1 0.80.
**Dropping the dominant study** (GSE167036, 13.9% of cells; the prioritised follow-up): TOX retains
**0.96**, BATF 0.95, PRDM1 0.96.

**The population survives, and by how much: 0.79–0.91 of effect size under depth + cell-cycle
matching, and 0.95–0.96 without the dominant study** — ranges over all six TFs tested; for the three
submitted candidates, 0.80–0.89 and 0.95–0.96. (The two controls have different retention ranges and
are not pooled into one figure.) The one
precedent gene that does survive on my axis is **GAPDH (dz +2.51)** — a glycolytic/activation signal
I cannot separate from the exhaustion programme at this depth. Flagged, not explained away.

> **A methods defect I hit and corrected mid-run.** My first pass at both controls showed collapse
> (TOX retained 0.25; STAT3 *reversed* sign). The cause was not biology: `IL.pseudobulk` subsets
> genes **before** CP10K normalisation, so passing a 36-gene list renormalises every value against
> the receptor panel itself. Identical cells, 36 genes vs 11,247: STAT3 dz **−0.879 → +1.783**.
> I kept the verified computation and re-ran the controls on the full gene universe rather than
> reporting a refutation. **This was a broken computation, not a refuted hypothesis**, and no
> contaminated value reached any exported file (verified in
> `scorer_output.json → correction_propagation_check`).

**Independent-evidence counts**, stated once and counted once:

| quantity | value |
|---|---|
| cells in the comparison | 55,338 (of 354,533 CD8 development) |
| samples, any | 1,131 |
| **samples paired — the actual replication unit** | **110** |
| **identifiable donors** | **UNAVAILABLE** — Januszyk `obs` has no donor column; `sample` is the finest unit and donor identity is **not resolvable across studies** |
| studies / entering J2 | 107 / 19 |
| cancer types / entering J1 | 31 / 14 |

The two arms are a **within-sample paired contrast, not independent replication of each other**. The
three annotation variants in Part 5 reuse the **same patients** — sensitivity checks, not
replication. **Effect on J2:** its donor criterion is met by a *sample-level proxy*; if any patient
contributed more than one sample, 110 is an **upper bound** on independent donors, and the staged
data cannot rule that out.

## 3. The evidence-labelled regulatory map

`regulatory_map.csv`. Prior edges from **OmniPath**, built with the repo's own
`benchmarks/build_interactions.py` (514,290 edges, 15 evidence types) — `reference/interactions_human.csv`
**ships in neither the repo nor the data root**, so I rebuilt it (declared substitution).

**Exists and differs are separate columns meaning different things.** Each row carries
`evidence_type` + `prior_source` (the relationship *exists* — a database record, not observable in
scRNA-seq) and separately `delta_z`/`p_perm`/`q_bh` (the transcripts' across-sample co-expression
*differs*). A changed correlation is not a changed interaction.

**The bound that caps everything downstream: 131 of 334 prior edges (39.2%)** have both partners
detectably expressed in both populations (reference value on its own panel: 203/664 = 30.6%).

**The shuffled-edge null, like-for-like on the 131 detectable edges:**

| | edges tested | sig. at p<0.05 | sig. at q_BH<0.05 |
|---|---|---|---|
| **real network** | 131 | 9 (**6.9%**) | **0** |
| **shuffled (5 rewirings)** | 114 | 12.0 (**10.5%**) | **0** |

**The shuffled control returns a higher rate than the real network.** By the card's own rule this is
not a network, so **I draw and interpret no communities from it.** Zero edges survive multiplicity
correction either way. The reference run's contrast was 459 null edges vs Chung's claimed zero; mine
fails the same test harder.

**A structural finding for the C6 regulator→receptor layer: TOX has zero curated edges onto the
30-gene receptor panel in OmniPath. So does BATF.** PRDM1 has exactly one (TGFBR2,
`physical_binding`, **1 source, 0 PMIDs**) and it shows no differential signal (delta_z −0.015,
p_perm 0.918). The canonical exhaustion TFs have no prior-edge path to the receptors they are
supposed to regulate — the same structural blindness the prereg documents for chromatin regulators.

**Prior-source independence:** before counting two records as two lines of evidence I checked
whether they share PMIDs. **There are no multi-evidence-type edges on TOX, BATF or PRDM1 at all**, so
the question does not arise — and PRDM1's single edge carries **zero PMIDs**, so its provenance is
**could not be determined**. Nothing here is two independent lines of evidence.

## 4. The method extension, evaluated — a credible negative

**Prediction stated before running** (`method_extension.json`): *partner-smoothed selectivity*,
s'(g) = 0.5·s(g) + 0.5·mean(s(partners(g))), partners from the evidence-labelled prior edges.
Rationale: chromatin regulators are invisible to motif/regulon methods (prereg §11: 0 of 8
chronic-selective hits get a regulon) but **do** carry curated partners. **Fails if** the smoothed
Spearman is ≤ baseline + 0.05 or the hit rate does not rise.

**Independent evidence:** the Baxter 2023 in vivo CRISPR screen (`delta_chronic_minus_acute_d15`),
216 of 219 screened human symbols scored, all 8 chronic-selective present — functional data, not
expression, fully independent of Januszyk.

| | Spearman vs Baxter | hit rate top-50 |
|---|---|---|
| baseline (expression-only paired selectivity) | −0.0290 | 0.02 |
| extension (partner-smoothed) | −0.0567 | 0.02 |
| **delta** | **−0.0277** (predicted ≥ +0.05) | **0.0000** |

Against a rewired-edge null (n=200): observed delta −0.0277, null mean +0.0077, sd 0.0176,
**p = 0.135**.

### Verdict: **no measurable difference.**

Not "hurt" — the drop sits inside the null. And the caveat that matters more than the verdict:
**the baseline itself has no signal** (−0.029, n=216, SE≈0.068), so this compares two methods that
both fail to track the screen. Ablation (`interaction_layers.layer_ablation`, leave-one-layer-out):

| removed_layer | n_edges | spearman_vs_baxter | delta |
|---|---|---|---|
| <none: full model> | 275217 | -0.0567 | 0.0 |
| ligand_receptor | 274614 | -0.0567 | 0.0 |
| phosphorylation | 262492 | -0.0565 | 0.0002 |
| physical_binding | 228269 | -0.039 | 0.0177 |
| shared_complex | 87868 | -0.0942 | -0.0375 |
| tf_target | 248417 | -0.0639 | -0.0072 |

Removing `physical_binding` moves it +0.018 and `shared_complex` −0.038, both inside the null sd —
and **hit rate is 0.02 for every ablation**, i.e. the top-50 never changed. Per the card's own
caution, leave-one-layer-out is not Shapley and these layers overlap.

**On the `expression_z` baseline:** the card says compare against it (composite 0.487). That number
is **not computable on a two-population comparison** — `expression_z` z-scores across states, which
with two states is ±1 for every gene, and its composite is defined on Chung C1/C3, NOT APPLICABLE
here. I substituted the paired standardised mean difference and declare it.

## 5. The exported hypothesis, scored

`hypotheses.csv` — three rows (TOX, BATF, PRDM1), `population_confidence` **high** and
`mechanism_confidence` **low** as separate values, non-empty falsifiers, assays named
(`NALM6_repeated_antigen` for TOX/BATF — repeated antigen is the system that drives the state;
`BxPC3_organoid` for PRDM1, whose only prior partner is TGFBR2 and needs a TGF-β-rich context).

**`direction` is left EMPTY on all three rows.** My evidence is a cross-sectional association; it
supports no perturbation direction, and `s3-07` rule 2 says an unjustified direction is worse than
none.

**Then the gate refused the submission.**

```
$ python benchmarks/score3_januszyk.py submission        EXIT 1
{ "error": "hypotheses.csv has direction outside ['KO', 'OE']: ['']" }

$ python campaign/gates/stage3_gate.py submission        EXIT 1
problems: ["hypotheses.csv has direction outside ['KO', 'OE']: ['']"]
```

**No per-criterion verdict was produced** — the scorer raises before scoring anything. To isolate the
defect I re-ran a clearly-labelled diagnostic copy with `direction` forced to `KO`
(**not justified by the evidence; not my submission**): **scorer exit 0, gate exit 0, 3/3 advance.**

| candidate | J1 tumour type | J2 donor / study | J3 dropout | J4 bias control | J5 stability |
|---|---|---|---|---|---|
| CAND001 TOX | pass 14 groups, frac 1.000 | pass 110 / 0.991; 19 / 1.000 | pass retained 1.008 | pass obs 1.999 vs p95 0.407 | pass 3/3 |
| CAND002 BATF | pass 14 groups, frac 0.929 | pass 110 / 0.964; 19 / 0.895 | pass retained 1.005 | pass obs 2.014 vs p95 0.428 | pass 3/3 |
| CAND003 PRDM1 | pass 14 groups, frac 1.000 | pass 110 / 1.000; 19 / 1.000 | pass retained 1.009 | pass obs 2.099 vs p95 0.429 | pass 3/3 |

Every J criterion passes on the merits. **The sole blocker is the empty `direction` the card
requires.** I did not edit my results to pass.

**Chung calibration C1/C3: NOT APPLICABLE** — no TEXterm-like and no TRM-like population in this
comparison. Recorded and moved on; the comparison was **not** reshaped to unlock it.

**Regression:** `python campaign/gates/test_stage3_gate.py` → **22/22 cases behaved as specified**
(5 clean-pass controls, 17 defect fixtures), unchanged by my run.

---

## Declared deviations

1. **No cell subsample for the contrast.** All 354,533 CD8 development cells scored; the comparison uses all 55,338 cells of the two populations. No SCENIC/GRN run was attempted (this card does not require one), so no subsample was needed.
2. **Gene universe 11,247** of 19,923 (detected ≥1% in either population), with the Baxter 220, the 30-gene receptor panel and the CollecTRI TF list **explicitly unioned back in** (461 genes forced back) per the prereg warning about filtering out ground truth.
3. **`reference/interactions_human.csv` was absent** from repo and data root; rebuilt from OmniPath (retrieved Dec 3 2026) with the repo's own `build_interactions.py`.
4. **`expression_z` baseline substituted** (Part 4) — not computable on a two-population comparison.
5. **Donor = `sample`.** No donor column exists; consequences in Part 2.
6. **γδ count reproduces to +5.6%** (8,689 vs documented 8,231).
7. **5 rewirings** for the shuffled-edge null, not 100+; the real-vs-null gap runs the wrong way by a wide margin, so more rewirings would not change the conclusion.
8. **No Leiden/community step and no sparse graphical model** (Chung's route is optional): the network failed its own shuffled null, so no community was eligible for interpretation.
9. **J4's null is a paired label-flip** holding donor and study fixed — the repo's own null model for paired designs — not a study-label permutation; see `CARD_FEEDBACK.md` item 5.
