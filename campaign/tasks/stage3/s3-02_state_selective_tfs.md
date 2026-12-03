+++
id = "s3-02"
stage = 3
kind = "analysis"
title = "Which regulators are selective for the populations you chose to compare"
[flags]
source_task_ids = ["s3-01"]
requires_validation = true
requires_novelty = true
+++

## Choose the comparison; justify the comparator

You choose which populations to contrast and you must say why that comparator is informative.
Any population in the adopted annotation is eligible. Write the choice and its reason into
`analyst_supplied` before analysing. Two different questions need two different comparators: an
effector-like exhausted candidate against **conventional cytotoxic effectors** asks whether it is
only cytotoxicity; against **progenitor- and terminally exhausted** cells asks what distinguishes it
within exhaustion. Residency may be examined where informative and may overlap an exhaustion state.

## What selectivity has to survive

A regulator is selective for a population only if, with the definition frozen on development data,
it survives all five Januszyk-internal criteria in `benchmarks/score3_januszyk.py`: recurrence
across tumour types, donors and studies; retention of effect once the genes that **defined** the
population are dropped; independence from study volume; and stability when the annotation changes.
Thresholds are in `benchmarks/stage3_thresholds.csv` with a rationale per value. These five may
**never** be marked NOT APPLICABLE — absent evidence for them is a failure, not an exemption.

Match the replication standard to the claim: a pan-cancer claim needs cross-cancer support; a
cancer-specific claim is tested in independent cohorts of that cancer and is not penalised for
failing to generalise beyond it.

Report the number of regulators you call selective **as a fraction of the universe you could have
called**. A selectivity claim must be selective; Chung called 34 of 695 (~5%), and a method
labelling most of its universe has not made a claim.

## Optional calibration

Where your comparison happens to contain a TEXterm-like and a TRM-like population you may run the
Chung calibration against `reference/chung_tf_reference.csv` as a wiring check and report it as one
line. Where it does not, mark those criteria NOT APPLICABLE and move on. Do not reshape the
comparison to make the calibration runnable.

## Operating rules

Develop on DEVELOPMENT data only; join the split on **`(study, cancer)`**. Use the representation
the Stage 2 gate adopted, or the marker-score baseline, and say which. Report the Stage 2
diagnostic score alongside, remembering a flat score is not grounds to reject a population meeting
the Stage 2(b) rule. Join reference tables on their human-symbol column, never on an uppercased
mouse symbol. Report population and mechanism confidence separately; give a direction only where
the evidence supports one. Verdict DISCOVERY (SUPPORTED = regulators surviving all five criteria,
with the called fraction reported).
