+++
id = "s3-03"
stage = 3
kind = "analysis"
title = "Regulatory networks for a chosen comparison, and one method extension you must evaluate"
[flags]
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

## The method extension — the part of this card that is not optional

Scoring regulons and overlaying known protein interactions would satisfy the letter of a
"regulatory map" assignment and miss the question. **Propose and evaluate exactly one extension to
an existing regulatory method**, and report it whether or not it worked:

1. **State what your extension predicts** before you run it, in a form that could fail.
2. **Compare it against a simple baseline on the same available data** — the baselines are in
   `benchmarks/stage3_baselines.csv`; `expression_z` is the one to beat and it is cheap, so a more
   elaborate method that loses to it has learned something worth reporting.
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
prior edges touching the inhibitory-receptor panel (30.6%) had both partners detectably expressed.
Compute the equivalent number for your own panel and comparison — it caps everything downstream.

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

Verdict DISCOVERY (SUPPORTED = a network whose shuffled-edge null is empty or near-empty, carrying
communities with coherent and separately testable biology, plus a method-extension result —
positive or negative — that was compared against a baseline and ablated).
