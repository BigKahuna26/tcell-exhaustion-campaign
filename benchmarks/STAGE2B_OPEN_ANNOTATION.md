# Stage 2B — open sub-state annotation track

Status: DRAFT, to be frozen before Dec 7 2026.

## Why this exists

The Stage 2 benchmark scores a frozen 10-state vocabulary:

    naive, memory, effector, trm, tpex, tex, isg, proliferating, mait, other

That vocabulary is deliberately coarse, and it is coarse in exactly the two
places the science needs resolution:

- `tex` does not separate intermediate / effector-like exhausted from
  terminally differentiated exhausted. Chung et al.'s central contrast is
  TEXterm versus TRM, and their therapeutic result depends on it: Zscan20 and
  Jdp2 knockout reduced TEXterm while sparing TRM, whereas Hic1 and Gfi1
  knockout cost TRM.
- `memory` does not separate TCM / TEM / TEMRA, which Masopust et al. 2026
  define as distinct subsets.

So a method that produces a genuinely better, finer annotation currently earns
no credit for it, and Stage 3 cannot exploit it. Stage 2B fixes that without
touching the frozen benchmark.

**The Stage 2 scorer, its truth file and its baselines do not change.** Scorer
2.0 stays sha256-pinned in `FROZEN.sha256`. Stage 2B is additive.

## What a submission may add

Alongside the required `label` column (frozen vocabulary), a method may emit:

| file | contents |
|---|---|
| `label_fine` column | free-vocabulary sub-state call, one per cell |
| `label_fine_to_canonical.csv` | `label_fine, label` — a total, deterministic map |
| `label_fine_definitions.md` | one marker-level definition per name (Box 2 rule) |

Three hard rules:

1. **The map is declared before scoring and is total.** Every value appearing in
   `label_fine` must appear in the map. The frozen Stage 2 score is computed
   from the *mapped* labels, so a method cannot win by abandoning the
   vocabulary — it must still be right at the canonical level.
2. **Box 2 gate.** Masopust et al. 2026 Box 2 asks authors to define their cell
   names in the methods. Any name in `label_fine` without a marker-level
   definition in `label_fine_definitions.md` fails validation, and the whole
   Stage 2B submission is rejected. Names may be invented; undefined names may not.
3. **No new leakage surface.** Fine labels are developed on development data
   only, under the same role rules as Stage 2. Validation cells may be
   predicted, never inspected.

## How fine labels are judged

A finer annotation is only better if it is real and if it buys something. Three
measures, reported separately — there is no single composite, because the point
is to learn which splits are worth making.

**U1 — Stability.** Adjusted Rand index of `label_fine` against itself under
(a) donor bootstrap and (b) a reseeded rerun of the method. A split that does
not survive resampling is noise. Reported per fine label, not just overall.

**U2 — Separability.** Within each parent canonical class, cross-validated
classifier AUROC between the fine labels nested under it, with donor-grouped
folds. This asks whether the split carries signal beyond the parent class, and
grouping by donor prevents a patient-specific split from scoring well.

**U3 — Downstream utility, the one that matters.** Run the Stage 3 reference
pipeline twice on the same cells: once with the canonical labels, once with
`label_fine`. The payoff is the change in the Stage 3 criteria — principally
C1 (recovery of Chung's 34 TEXterm single-taskers) and C3 (AUROC separating
TEXterm from TRM reference TFs).

U3 is the heart of this track. It judges an annotation by whether it makes the
downstream biology work, rather than by agreement with somebody's cluster
names — which is the honest answer to "what is the best way to annotate these
cells", and is a question the published labels cannot settle, because no
published human atlas annotates TEXterm and TRM separately across cancers.

## Suggested sub-states

Not prescriptive. Methods may propose others, subject to the Box 2 gate.

| parent canonical | suggested fine labels | rationale |
|---|---|---|
| `tex` | `tex_int`, `tex_term` | Chung's TEXeff / TEXterm; Masopust Table 5 |
| `memory` | `tcm`, `tem`, `temra` | Masopust subset definitions v1.0 |
| `trm` | `trm`, `ex_trm` | Masopust distinguishes ExTRM |
| `tpex` | `tpex` | already resolved; no split suggested |

The Stage 3 analysis vocabulary in `score3.py` already accepts
`tex_int` and `tex_term`, so these flow straight through to U3.

## Reporting

A Stage 2B result is reported as the frozen Stage 2 composite (unchanged,
comparable to all other submissions and to the three baselines) **plus** the
U1/U2/U3 triple. A method that improves U3 without holding its Stage 2
composite has not improved annotation; it has traded accuracy for resolution,
and must say so.
