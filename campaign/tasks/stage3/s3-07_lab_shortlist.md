+++
id = "s3-07"
stage = 3
kind = "analysis"
title = "Evidence-ranked shortlist of genes to test in the lab co-cultures"
[flags]
source_task_ids = ["s3-06"]
requires_validation = true
requires_novelty = true
+++

Produce a **short, evidence-ranked list** of genes to consider for knockout or overexpression,
written for the assays that exist in this lab — a **NALM-6 repeated-antigen co-culture** and a
**BxPC-3 tumour organoid co-culture**. Available readouts are flow cytometry, 10x Flex,
Perturb-seq and cell counts, so a prediction that is **purely transcriptional is fully testable**
and is not a lesser candidate.

`hypotheses.csv` is the deliverable and its schema is enforced by the gate. Each row names:
`candidate_id`, `regulator`, `partner_or_pathway`, `subset`, `direction`,
`predicted_molecular_readout`, `predicted_cell_state_readout`, `assay`, `falsifier`,
`population_confidence`, `mechanism_confidence`.

Four rules the gate checks, and one it cannot:

1. **`assay` must be `NALM6_repeated_antigen` or `BxPC3_organoid`.** Name the one that could
   actually test the biology and say why that system is the right one.
2. **`direction` is `KO`, `OE`, or empty.** Leave it **empty where the evidence supports no
   direction** — an unjustified direction is worse than none.
3. **`falsifier` may not be empty.** State an outcome that would argue against the mechanism, not
   merely a weaker version of the same prediction.
4. **Population confidence and mechanism confidence are separate columns and must not be
   collapsed.** Being confident a population exists while treating its nominated partner as a
   hypothesis is the expected case, not a hedge.
5. The rule no gate can enforce: **keep the list short.** A ranked list long enough to contain
   everything has ranked nothing.

Both predicted readouts are required: the molecular change, and the cell-state change. Say which
could be read by flow and which needs Flex or Perturb-seq.

## Operating rules

Candidates must come from results that cleared `benchmarks/score3_januszyk.py`; a candidate whose
population did not advance may not appear. Develop on DEVELOPMENT data only; join the split on
**`(study, cancer)`**. No Chung TEXterm-TRM comparison is required for a candidate to qualify —
where it was not performed, those criteria are NOT APPLICABLE and cost nothing. State names follow
`docs/nomenclature.md`. Verdict DISCOVERY (SUPPORTED = a short ranked list whose every row carries
both readouts, a real falsifier, a named assay and two separate confidences).
