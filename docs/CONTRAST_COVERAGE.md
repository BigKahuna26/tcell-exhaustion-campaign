# Per-contrast coverage, before any score is interpreted

Januszyk **development** split only, 354,533 CD8 cells. The validation split and
every sealed label file were untouched: this script reads neither. Eligibility rules (module
definitions, quantile cut-points, the γδ rule, the 20-cell floor) were **frozen in the script
before any of these numbers existed**, and no validation performance has been viewed.

γδ cells excluded by the documented rule `TRDC>=2 & TRGC1+TRGC2>=1`: **8,689**.

## The two contrasts are not interchangeable

An effector-like exhausted candidate has to be separated from **two** things, and they are
different questions. Reported individually, never pooled:

| | vs conventional cytotoxic effectors | vs terminally exhausted |
|---|---|---|
| cells, arm A / arm B | 27,668 / 31,666 | 27,668 / 16,300 |
| samples with ≥20 cells in **both** arms | **101** | **140** |
| studies (paired samples) | 39 | 49 |
| cancers (paired samples) | 18 | 20 |
| identifiable donors | UNAVAILABLE - no donor column in Januszyk obs; sample is the finest unit | same |
| paired effect, median (IQR) | **5.93** (5.52–6.66) | **0.42** (0.18–0.63) |
| paired samples agreeing in sign | **100%** | **85%** |

**The effect against terminal exhaustion is ~14× smaller and fails sign consistency in
15% of paired samples.** A pooled score would be dominated by the
cytotoxic-effector contrast — the easy one — and would report a confidently separated population
while the biologically important comparison was weak. That is the failure mode this check exists
to prevent, and on this data it is not hypothetical.

## What this does and does not establish

**Both separations are partly definitional and neither is evidence on its own.** The populations
were cut on quantiles of the same modules used as the separation axes, so circularity inflates
both numbers. That makes the comparison *between* them the informative part, not either value:
even with circularity working in its favour, the terminal contrast returns a median paired effect
of 0.42. This is exactly what criterion **J3 (defining-gene dropout)**
exists to catch, and any candidate from these populations must clear it on non-defining genes
before the separation means anything.

## Coverage is adequate; the claim is not

Neither contrast is coverage-limited. Both clear the frozen bars comfortably — 101 and
140 paired samples against `min_donors` 5, 39 and
49 studies against `min_studies` 2, 18 and
20 cancers against `min_tumour_types` 3. The replication standard for a
**pan-cancer** claim is therefore met on breadth for both.

**The unresolved claim is "effector-like exhausted is a population distinct from terminal
exhaustion."** It is unresolved on effect size and consistency, not on coverage — more cells,
studies or cancers will not settle it. What would: deriving the two populations without the
terminal module in their definitions, then re-measuring separation on genes excluded from both
definitions.

A **cancer-specific** claim would need re-checking per cancer: 20 cancers
across 140 paired samples averages ~7 samples per cancer, so
within any single cancer the paired count can fall below the 5-sample floor. Pan-cancer breadth
does not transfer to a per-cancer claim.
