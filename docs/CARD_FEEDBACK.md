# CARD_FEEDBACK — what the card told me to do that was unclear, impossible, or led nowhere

Worker's-eye view of `s3-03_tf_networks.md`, `s3-07_lab_shortlist.md` and `STAGE3_PREREG.md`,
written while following them. Ordered by how much damage each would do on Dec 7.

---

## 1. BLOCKER — the cards require an empty `direction`; the scorer rejects it

`s3-07` rule 2: *"`direction` is `KO`, `OE`, or empty. Leave it **empty** where the evidence supports
no direction — an unjustified direction is worse than none."* The prereg repeats it (C7), and so
does `s3-03` ("only where the evidence supports one").

`score3_januszyk.py` does this:

```python
DIRECTIONS = ("KO", "OE")
bad_dir = sorted({r["direction"] for r in tables["hypotheses.csv"]} - set(DIRECTIONS))
if bad_dir:
    raise ScoringError("hypotheses.csv has direction outside %s: %s" % ...)
```

`""` is not in `DIRECTIONS`, so an empty direction **raises before a single criterion is scored**.
Measured on my run: card-compliant submission → scorer exit 1, gate exit 1, no per-criterion output
at all. Same submission with `direction="KO"` → exit 0, 3/3 advance.

**A worker who follows the card is failed. A worker who invents a direction the card calls "worse
than none" passes.** The gate rewards exactly the epistemic error it was written to prevent, and it
does so silently — the error message names the schema, not the contradiction, so a worker on the day
will most likely "fix" it by inserting a fabricated direction and never mention it.

**Fix (one line):** `DIRECTIONS = ("KO", "OE", "")`, plus a fixture. Which brings me to:

**None of the 22 regression cases covers an empty direction.** `fixtures/clean_pass/hypotheses.csv`
has `KO`, `OE`, `KO`. The suite has a defect fixture for an out-of-vocabulary *assay* and for an
empty *falsifier*, but the one field the cards explicitly say to leave blank is untested in both
directions. The suite passes 22/22 before and after my run and would not have caught this.

## 2. BLOCKER — `reference/interactions_human.csv` does not exist anywhere

`s3-03` says every edge carries `evidence_type` and `prior_source` "(`benchmarks/interaction_layers.py`)",
and `load_interactions()` defaults to `reference/interactions_human.csv`. That file is **not in the
repo** (`reference/` holds only `baxter_epi_reference.csv` and `chung_tf_reference.csv`) and **not in
the data root**. `build_interactions.py` cannot regenerate it either — it reads five raw TSVs from
`raw/` plus `RETRIEVAL_DATE.txt`, none of which are staged.

I recovered by fetching the five dumps from omnipathdb.org and running the repo's own builder
(514,290 edges). **That cost a live network dependency on a card that otherwise runs offline**, and
on Dec 7 an agent behind a blocked allowlist simply cannot do Part 3 of this card. Either freeze the
built CSV into the repo or stage the `raw/` dumps.

Same gap for `reference/protein_study_bias.csv`, which `study_bias_report` needs — it is derived
from the missing file, so the module's documented "control 1" is unreachable out of the box.

## 3. SERIOUS TRAP — `interaction_layers.pseudobulk` renormalises against whatever gene list you pass

Not a card defect; a defect in the infrastructure the card tells you to use, and the one that nearly
cost me the result. `pseudobulk` subsets genes **before** computing CP10K:

```python
if genes is not None:
    X = X[:, keep]          # subset first
...
cp10k = tot / max(tot.sum(), 1) * 1e4   # then normalise over the subset
```

So the library-size denominator is the sum over the genes you supplied. Passing a focused panel —
the natural thing to do when re-running a control on a handful of candidates — silently renormalises
every value against that panel. Measured, identical cells, 36-gene list vs 11,247-gene list:

| gene | 36-gene list | full list |
|---|---|---|
| TOX | +0.484 | +1.999 |
| BATF | +0.218 | +2.014 |
| STAT3 | **−0.879** | **+1.783** |

**STAT3 reverses sign.** My first run of both the depth-matching control and the leave-study-out
control used the short list, and both appeared to refute the population (retention 0.08–0.25). They
were wrong. On the full universe the same controls retain 0.79–0.96.

This is a result-reversing footgun that produces *plausible* numbers — a collapse under a control
reads as an honest negative, which is exactly what this exercise rewards, so nothing flags it. I
caught it only because both controls collapsed by suspiciously similar amounts while removing very
different things.

**Fix:** normalise over all genes and subset after, or raise when `genes` is passed with a
`normalise_over` argument forcing the choice. At minimum, docstring it in red.

## 4. IMPOSSIBLE AS WRITTEN — "compare against `expression_z`" on a two-population comparison

`s3-03` step 2 and prereg C8 both say to compare against `benchmarks/stage3_baselines.csv`, where
`expression_z` sits at composite 0.487 and is "the one to beat".

`expression_z` is *mean expression per state, z-scored across states*. With **two** populations the
z-score is ±1 for every gene — the statistic is degenerate and carries no ranking information. And
the 0.487 composite is built from C1/C3, which are **NOT APPLICABLE** on any comparison lacking a
TEXterm/TRM pair — i.e. on every Januszyk comparison, by the prereg's own §9.

So the card's headline benchmark **cannot be computed on the comparison the card suggests**. The
card simultaneously (a) suggests effector-like exhausted vs conventional effectors, (b) says the
Chung criteria are NA for it, and (c) tells you to beat a number defined only on those criteria.
I substituted the paired standardised mean difference and declared it, but every agent will hit this
and each will substitute something different, making their C8 results mutually incomparable.

**Fix:** publish a two-population baseline, or state the substitution rule on the card.

## 5. UNDER-SPECIFIED — the submission schema does not define its own units

`reproducibility.csv` wants `group_type, group, n_cells, n_called, n_total` and the scorer computes
`n_called/n_total > 0.5` per group. **Nothing says what `n_called` and `n_total` count inside a
group.** The clean fixture has `tumour_type, LUAD, 400, 8, 10` — 8 of 10 *of what*? Samples? Donors?
Bootstrap resamples? Cells? Each reading gives a different J1/J2 and all pass the schema.

I used: `n_total` = paired samples in the group, `n_called` = those whose paired delta has the
overall sign; for `donor` groups, one paired observation each (`n_total=1`). That is defensible and
declared, but it is a *choice*, and two agents making different choices will produce J-criteria that
cannot be compared. **J1–J5 are the advancement criteria — their units should not be a matter of
taste.**

Related: **`study_bias_control.csv` is named for a control it cannot express.** The gate docstring
calls it "permutation of study labels", but for a within-sample *paired* design permuting study
labels leaves every paired delta untouched — the statistic barely moves, and a real effect would
fail. I used the repo's own null for paired data (paired label-flip holding donor and study fixed)
and declared it. The column names and the docstring disagree about what is being controlled.

## 6. UNDER-SPECIFIED — J3 "remove the defining genes" has no meaning for a per-gene statistic

J3 asks for the effect size "when the genes that *defined* the population are removed". For a
regulon- or module-based statistic that is a real test. For a **per-gene** statistic like a TF's own
expression, removing *other* genes changes nothing — except, because of item 3, it silently changes
the normalisation denominator. So J3 either tests nothing or tests normalisation, depending on an
implementation detail the card never mentions. My candidates retained 1.005–1.009, which is a pass
that means very little. The card should say what J3 is for when the statistic is per-gene.

## 7. LED NOWHERE — the γδ hazard rule is not on the card

The card says to rule out "the ~8,200 development cells carrying γδ TCR transcript". The actual rule
(`TRDC>=2 & TRGC1+TRGC2>=1`) is in a table on line 81 of `RECONSTRUCTION.md`. A worker applying the
obvious reading — any γδ transcript — gets **134,016 cells (37.8%)**, 16× the stated figure, and
would reasonably conclude the CD8 selection is unusable. TRDC is detected at low level in αβ T cells,
so the threshold is load-bearing. **Put the rule on the card.** (Applying it, I get 8,689 vs the
documented 8,231 — a +5.6% gap I could not close and have flagged.)

## 8. The card's DISCOVERY verdict and the gate measure different things

`s3-03` defines SUPPORTED as *"a network whose shuffled-edge null is empty or near-empty, carrying
communities with coherent and separately testable biology, plus a method-extension result"*.
`score3_januszyk.py` checks **none of those** — not the null, not communities, not the extension. It
checks J1–J5 and the hypothesis schema.

My run is the clean demonstration: my network **failed** its shuffled null (real 6.9% vs null 10.5%),
so by the card's verdict I have no DISCOVERY — yet the diagnostic scoring run advances **3/3
candidates with every criterion passing**. A submission can be SUPPORTED by the gate and
unsupported by the card simultaneously, and nothing reconciles them. On Dec 7 the gate's answer is
the one that will be recorded.

Minor, same family: `regulatory_map.csv` and `method_extension.json` are required deliverables that
**no scorer reads**. The only risk they carry is that the gate scans *every* CSV in the submission
directory for verdict-like column names — a map with a `status` or `conclusion` column fails the
whole submission. Worth one line on the card.

## 9. Smaller things

- **The task brief points at `benchmarks/test_stage3_gate.py`; the suite is at `campaign/gates/test_stage3_gate.py`.** The brief's path does not exist.
- **`NA_FORBIDDEN` uses criterion names that appear nowhere else.** It lists `cross_study_recurrence`, `separation_from_alternatives`, `no_single_driver`, `study_bias_independence`, `annotation_stability`, while the scorer emits `J1_cross_tumour_type` … `J5_annotation_stability`. `resolve_na()` is never called on the J-criteria, so the NA machinery the prereg describes at length is **dead code** on the advancement path. A worker trying to mark something NOT APPLICABLE would find nothing to mark.
- **The scorer validates that `falsifier`, both readouts and `partner_or_pathway` are non-empty, but not `population_confidence` / `mechanism_confidence`** — the two fields `s3-07` rule 4 says "must not be collapsed" can both be blank and still pass.
- **The 203/664 = 30.6% expressed-edge bound is not reproducible as stated**, because the panel behind it is not defined. "Prior edges touching the inhibitory-receptor panel" gives 400 edges on my rebuild; the full 30-gene panel gives 2,029; my regulator↔receptor map gives 334. I reported 131/334 = 39.2% and said which panel it is. The card should name the panel with the number.

---

## What worked well, and should not be changed

- **"You choose the comparison and justify it"** is the right instruction. It forced a real design decision — matching both arms on cytotoxicity so the comparator rules out the obvious alternative — rather than a default contrast.
- **The exists-vs-differs separation in `interaction_layers.py`** is the best thing in the repo. The docstring's guardrail stopped me writing "TOX–PDCD1 is a TEX edge" and made me check, and find, that no such curated edge exists at all.
- **Demanding the shuffled-edge null be *reported***, not just run, is what turned my network into an honest negative instead of eight interpretable communities.
- **"A credible negative is a full result"** is stated often enough to be believable, which is why I was willing to report an extension that did not work.
