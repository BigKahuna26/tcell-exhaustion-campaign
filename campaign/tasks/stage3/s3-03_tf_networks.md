+++
id = "s3-03"
stage = 3
kind = "analysis"
title = "Regulatory networks for a chosen comparison, and one method extension you must evaluate"
[flags]
source_task_ids = ["s3-01"]
requires_validation = true
requires_novelty = true
+++
## Start by choosing a comparison and saying why

**You choose which T cell populations to compare, and you must justify the comparator.** There is
no fixed axis for this card. Any population in the adopted annotation is eligible, including ones
no published atlas names. Write the choice and its reason into `analyst_supplied` before you
analyse anything: *which two (or more) populations, and what the comparator rules out.*

Worked example of a justified pair, not a required one: if you are characterising an
**effector-like exhausted** candidate, comparing it with **conventional cytotoxic effectors** tests
whether it is only capturing cytotoxicity, and comparing it with **progenitor- and terminally
exhausted** cells establishes what distinguishes it *within* exhaustion. Those are two different
questions and they need two different comparators. Residency may be examined wherever it is
informative, and **a residency program is allowed to overlap an exhaustion state** — they are not
exclusive. Running every pairwise comparison is neither required nor rewarded.

Before interpreting any new CD8 population, show it is not an artefact of the two known hazards in
`docs/RECONSTRUCTION.md`: the ~8,200 development cells carrying γδ TCR transcript that sit inside
the CD8 selection, and the 7,404-component graph fragmentation (97.8% GSE167036) that appears when
the authors' sketch step is skipped.

**The γδ rule is `TRDC >= 2 & TRGC1 + TRGC2 >= 1`** (8,231 cells). Use it as written and quote it
with the number. The threshold is load-bearing, not decorative: TRDC is detected at low level in αβ
T cells, so the obvious permissive reading — any γδ transcript — flags 134,016 cells (37.8%), 16×
as many, and would lead you to conclude the CD8 selection is unusable.

## The method extension — the part of this card that is not optional

Scoring regulons and overlaying known protein interactions would satisfy the letter of a
"regulatory map" assignment and miss the question. **Propose and evaluate exactly one extension to
an existing regulatory method**, and report it whether or not it worked:

1. **State what your extension predicts** before you run it, in a form that could fail.
2. **Compare it against a simple baseline on the same available data** — the baselines are in
   `benchmarks/stage3_baselines.csv`; `expression_z` is the one to beat and it is cheap, so a more
   elaborate method that loses to it has learned something worth reporting.
   **If your comparison has only two populations, `expression_z` is not computable** — it z-scores
   mean expression across states, which with two states is ±1 for every gene and carries no
   ranking information, and its 0.487 composite is defined on the Chung C1/C3 criteria that are
   NOT APPLICABLE without a TEXterm/TRM pair. In that case use the **paired standardised mean
   difference** (per-sample paired delta between the two arms, standardised) as the baseline, so
   every two-population submission uses the same one and the C8 results stay comparable. Declare
   the substitution either way.
3. **Ablate your own layer.** Remove the interaction layer you added and re-run. Report what changes.
   `interaction_layers.layer_ablation` does this for any scoring function.
4. **Answer the question in those terms:** does adding TF partners, signalling proteins or
   chromatin-complex membership **improve candidate ranking on independent evidence** — helped,
   hurt, or no measurable difference? **A credible negative result is a full result** and is
   accepted. An uninterpretable one is not.

Measured precedent, so you know this is a real risk and not a formality: on the frozen reference
run, removing the `tf_target` layer *raised* the hit rate from 0.059 to 0.084, because that layer
contributed 60 testable edges and zero hits — pure multiplicity burden on that contrast. Note also
that leave-one-layer-out is not a Shapley decomposition: `shared_complex` and `physical_binding`
overlap, so a near-zero marginal contribution means "redundant with the other layers", not
"uninformative in isolation".

## Building the network

Chung et al.'s route is a **starting point, available and not required**: average edge weights per
TF–regulatee pair across samples, drop low-variance regulatees, take Spearman correlation of edge
weights between TF pairs over shared regulatees, fit a sparse graphical model, partition with
Leiden at resolution 0.9, and enrich the communities. Two measured cautions from the reference run
before you copy it: their `sd > 1` regulatee filter keeps **exactly one** regulatee on SCENIC's
weight scale, so it needs an adaptive cutoff; and at the α giving their ~15% density the shuffled
null still returns **459 edges**, 18.8% of the real count, where they reported zero — α ≈ 0.08 is
where the null empties here.

**Run the shuffled-edge null on your own network and report the edge count it produces.** A network
whose shuffled control returns a comparable number of edges is not a network, and no community
drawn from it may be interpreted.

## Optional calibration

If — and only if — your chosen comparison contains a TEXterm-like and a TRM-like population, you
may additionally run the Chung TEXterm–TRM calibration and report agreement with
`reference/chung_tf_reference.csv` as a wiring check. Where your comparison has no such pair, mark
the Chung-specific criteria **NOT APPLICABLE**; that is a recorded status, not a failure, and it
costs you nothing (`benchmarks/score3_januszyk.py`, `NA_ELIGIBLE`). Do **not** reshape your
comparison to make the calibration runnable.
## Edge semantics and what a result licenses

Every edge in your map carries its `evidence_type` from the closed vocabulary — physical binding,
shared complex, phosphorylation, TF–target, co-expression, computational inference — and its
`prior_source` (`benchmarks/interaction_layers.py`). **Evidence that a relationship exists is
reported separately from evidence that it differs between your compared populations.** scRNA-seq
observes neither binding nor phosphorylation nor localisation, so a prior edge is never
subset-specific on its own, and a changed co-expression is **not** evidence of a changed
interaction. State what each significant row licenses and what it does not.

One bound to report before interpreting anything: on the reference substrate only **203 of 664**
prior edges had both partners detectably expressed (30.6%). That denominator is **edges with at
least one partner in the 9-gene inhibitory subset of the receptor panel** (PDCD1, HAVCR2, LAG3,
TIGIT, CTLA4, BTLA, CD160, CD244, VSIR) — not the full 30-gene panel, which gives a different
number. Name the panel you used beside your own figure, because the fraction is meaningless
without it, and compute the equivalent for your comparison: it caps everything downstream.

## Operating rules

Use the state representation the Stage 2 gate adopted (knowledge base and the filed Stage 2
report); if none was adopted, use the marker-score baseline and say so. Stage 3 results are
conditional on the labelling used: report the Stage 2 diagnostic score of that labelling next to
your result, remembering that a flat benchmark score is **not** a reason to reject a population
that meets the Stage 2(b) advancement rule. Develop on DEVELOPMENT data only (Januszyk
`split == "development"`, benchmark rows with role `development`); attach the split by joining
`januszyk_split_v1.csv` on **`(study, cancer)`**, never `study` alone.

Report **population confidence and mechanism confidence separately** — a well-replicated population
may carry a speculative partner, and that is a reportable combination. Specify a perturbation
direction **only where the evidence supports one**. State names follow
`$CAMPAIGN_REPO/docs/nomenclature.md`; a population name absent from
`campaign/state_vocabulary.csv` needs a marker-level definition in `analyst_supplied` or submit
refuses the payload.

## Report each contrast separately — never pool them

A candidate compared against more than one alternative has **more than one result**, and they do
not average. Before interpreting any score, report per contrast: cells per arm, **samples with
enough cells in both arms** (the paired replication unit), studies, cancers, and identifiable
donors — marking donors UNAVAILABLE here, because Januszyk `obs` has no donor column and `sample`
is the finest unit.

**This is measured on our own data, not hypothetical** (`docs/CONTRAST_COVERAGE.md`). For an
effector-like exhausted candidate on the development split:

| | vs conventional cytotoxic effectors | vs terminally exhausted |
|---|---|---|
| paired samples (≥20 cells both arms) | 101 | 140 |
| studies / cancers | 39 / 18 | 49 / 20 |
| paired effect, median | **5.93** | **0.42** |
| paired samples agreeing in sign | **100%** | **85%** |

The effect against terminal exhaustion is **~14× smaller** and inconsistent in 15% of samples. A
pooled score is dominated by the easy contrast and would report a confidently separated population
while the question that matters — *is this distinct from terminal exhaustion, or a slice of it?* —
stayed unanswered. **Report the weak contrast as prominently as the strong one.**

If a contrast has too little independent coverage to decide, **name the claim that remains
unresolved** rather than reporting the pooled number. And distinguish a claim that fails on
coverage from one that fails on effect: more cells fix the first and cannot fix the second.

**Match the replication standard to the claim.** Pan-cancer breadth does not transfer to a
cancer-specific claim: 20 cancers across 140 paired samples averages ~7 samples per cancer, so
within one cancer the paired count can fall below the 5-sample floor.

**Freeze the eligibility rules before you look at validation performance** — population
definitions, cut-points, the γδ rule and any cell floor — and say in `analyst_supplied` that you
did. Development data and the permitted split metadata are for planning; sealed labels stay
sealed.

## Report coverage before interpreting any absence

**An absence is not a finding until you have shown the method could have found it.** Before you
write that something is not there, report the funnel for your comparison, per evidence source
(`interaction_layers.coverage_funnel`):

1. **eligible** — how many candidate regulators or interactions were in scope;
2. **evaluable** — how many the method could actually assess;
3. **recovered** — how many it called.

The gap between the first two is the ceiling, and quoting a recall against a denominator the
method cannot reach is a coverage statement wearing a recall's clothes. Measured precedent: only
**11 of Chung's 34** TEXterm single-taskers ever obtain a SCENIC regulon, so that method's ceiling
is 0.324 — 3 recovered is 0.088 of eligible but 0.273 of evaluable, and only the pair is honest.
On the chromatin side, **50 of 220** Baxter symbols are in the SCENIC TF universe, 10 get a
regulon, and **none of the 8 chronic-selective hits does**; ARID2, PBRM1 and BRD7 have no motif
entry at all.

**Calibrate each evidence source against known examples where feasible.** Pick relationships
already established in the literature that the source *should* return, and report how many it
does. A source that misses most of its known positives has not produced evidence of absence about
anything else, and you should say so rather than reporting its silence as a result.

These controls are **diagnostic, never gating.** A novel finding in a poorly covered corner is
still a finding and still advances — it simply carries its coverage honestly.

## In the exported map, say which kind of absence it is

Four causes of "no hit" lead to four different conclusions. Every row of `regulatory_map.csv`
carries a `coverage_status` from `interaction_layers.COVERAGE_STATUS`:

| status | means | what it licenses |
|---|---|---|
| `NOT_COVERED` | no resource has a record of this relationship | nothing about the biology — a statement about the database |
| `NOT_EVALUABLE` | a record exists, but this assay cannot test the proposed claim | the hypothesis is untested, not unsupported |
| `EVALUATED_NO_DIFFERENCE` | tested with adequate power, no difference detected | a real negative, bounded by that power |
| `EVIDENCE_AGAINST` | independent evidence argues against the proposed difference | the strongest negative available here |

`DIFFERENCE_DETECTED` is the positive case. **Record the method's own limits explicitly**: scRNA-seq
cannot observe a transport protein changing a TF's nuclear localisation — the transcripts can be
identical while the mechanism operates — so that row is `NOT_EVALUABLE`, never
`EVALUATED_NO_DIFFERENCE`. Worked example from the dry run: TOX and BATF have **zero** curated
OmniPath edges onto the receptor panel. That is `NOT_COVERED`, and written as a bare "no hit" it
reads exactly like a biological negative.

## Trace a shortlisted interaction to the experiment behind it

For any TF–protein or chromatin interaction you shortlist, trace the **strongest supporting claim
to the original experiment** where feasible, and record **what was measured and in which cell type
or condition**. A database may be perfectly correct that two proteins bind — in a HEK293
overexpression pulldown — while the claim that their interaction *differs between progenitor- and
effector-like exhausted T cells* remains an untested hypothesis. Those are different claims and the
map must not blur them.

**If two databases cite the same experiment, count it once.** Two records agreeing because they
were curated from one paper is one piece of evidence, not two, and inflates apparent independent
support. Report how you checked (shared PMIDs is the cheap check) and say "could not determine"
where the provenance does not resolve — the dry run found PRDM1's single receptor-panel edge
carries **zero PMIDs**, so its provenance is unresolvable and it cannot count as independent
support for anything.

## The card's verdict and the gate measure different things — on purpose

Verdict DISCOVERY (SUPPORTED = a network whose shuffled-edge null is empty or near-empty, carrying
communities with coherent and separately testable biology, plus a method-extension result —
positive or negative — that was compared against a baseline and ablated).

`benchmarks/score3_januszyk.py` checks **none of those**. It scores J1-J5 and the hypothesis schema
on individual candidates. The two can disagree, and a worked case exists: a run whose network
failed its shuffled null (real 6.9% vs null 10.5%) still had 3 of 3 candidates advance with every J
criterion passing. **That is not a contradiction to resolve by picking one.** The gate asks whether
a *candidate regulator* is reproducible; the card asks whether your *network* is interpretable. A
candidate can be solidly reproducible while the network you drew around it is noise.

So: report both, and never let the gate's exit code stand in for the card's verdict. If your
shuffled null fails, say so in the report and draw no communities — even when the gate passes you.

Note also that `regulatory_map.csv` and `method_extension.json` are required deliverables that **no
scorer reads**. Their only gate interaction is a hazard: the gate scans every CSV in the submission
directory for verdict-like column names, so a map carrying a `status` or `conclusion` column fails
the whole submission.
