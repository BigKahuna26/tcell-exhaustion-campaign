# Benchmark v2 (2 Dec 2026, scorer 2.0) -- current

**Why.** The pre-hackathon dry run showed two defects in v1's Tpex-vs-memory test (criterion C4 and the adoption floor):
1. *The pools were shipped as class-pure files.* Every cell of `cha_tmem` and `zhang_mem` was a memory negative, so a method
   could compute its own memory->Tpex rate (an adoption criterion) before submitting, and v1 pool-B negatives were also
   identifiable without biology: 2,071 of 4,927 were 3-prime cells while every tumour-specific cell is 5-prime, and some
   came from samples with no tumour-specific cells.
2. *The floor rewarded never calling Tpex.* It bounded only false Tpex calls on memory cells. The random floor (0.007)
   and the Januszyk-label transfer (0.000, recall 0) passed it, and the dry-run method was adopted with Tpex recall 0.10.

**Changes** (`build_eval_sets.py`, `fetch/make_memory_dilution_pools.py`, `score.py` 2.0):
- `cha_mix` (+ `_d50`, `_d25`): all 16,599 GSE286827 tumour-specific CD8 + the 2,856 pool-B v2 negatives (5-prime Tmem from
  the same 30 samples / 16 patients), shuffled, opaque ids, **no metadata columns**. C1/C2/C5/C6 use its tumour-specific
  cells only (same truth as v1 `cha_ts`).
- `zhang_mix`: the 16,599 pool-A negatives (GSE266919 Tn/Tem; unchanged from v1) + the 5,993 pool-C Tcm + 16,599 other
  GSE266919 CD8 cells (every other Subset), shuffled, opaque ids, no metadata columns.
- Retired: `cha_ts`, `cha_ts_d50`, `cha_ts_d25`, `cha_tmem`, `zhang_mem`, `zhang_tcm`. Kept and verified identical to v1:
  `zheng_val` (+ depth), `zheng_chol_ss2`, `cha_all`, `januszyk_heldout`. Truth: `_sealed/truth_v2.csv.gz`.
- Floors (adoption): in pool A and pool B, memory->Tpex <= 0.25 **and separation = Tpex recall - memory->Tpex >= 0.10**.
  Random calling or never calling Tpex gives separation 0. The 0.10 margin is a pre-registered "clearly above chance"
  bar, set while knowing the v1 dry-run method's separation (+0.01/+0.02); no campaign method has run on v2.
- C4's formula is unchanged (it already used max(0, separation)); chance macro-F1 for `cha_mix` re-measured: 0.0574.

**Known residual signal.** In `cha_mix` memory negatives detect fewer genes than tumour-specific cells (AUC 0.32;
library size AUC 0.44): resting cells carry less RNA. This is biology-linked, not a label artefact, and is left in.

**v2 baselines** (`baselines.csv`; scorer sha256 in `FROZEN.sha256`):

| baseline | composite | C2 | C4 | AUC Tex vs Tpex | Tpex recall | memory->Tpex A / B | separation A / B | floors |
|---|---|---|---|---|---|---|---|---|
| prior-random floor | 0.029 | 0.057 | 0.000 | 0.497 | 0.007 | 0.007 / 0.007 | 0.000 / 0.000 | fail |
| marker score | 0.380 | 0.312 | 0.303 | 0.879 | 0.082 | 0.144 / 0.175 | -0.062 / -0.093 | fail |
| Januszyk labels (kNN transfer) | 0.269 | 0.139 | 0.332 | 0.915 | 0.000 | 0.000 / 0.000 | 0.000 / 0.000 | fail |

No baseline separates Tpex from memory; that is the open problem the floor now encodes. Re-running the frozen v1
dry-run method (GP-EXH, predictions bit-identical on the kept sets) under v2 gives composite 0.439 and C2 0.362 but
separation +0.011 / -0.013, so it is not adopted.

**Stage-2 adoption rule (hooks.adoption):** complete, composite > 0.380, worst held-out macro-F1 (C2) > 0.312, and all
four floors.

---

# v1 record: scorer calibration (done once, before freezing; no campaign method had run)

Three baselines were run through `run_method.py` on every evaluation set and scored. The first draft of the
scorer rewarded a useless method on four criteria; each definition was changed BEFORE the scorer was frozen.

| criterion | draft definition | prior-random floor under draft | change | floor after |
|---|---|---|---|---|
| C3 | 0.6 bio + 0.4 mixing | 0.330 (a random embedding mixes batches perfectly) | bio x (0.5 + 0.5 mixing) | 0.001 |
| C5 | 0.5 rare recall + 0.5 (1 - ECE) | 0.433 (a prior-only predictor is perfectly calibrated) | Brier skill vs the frozen development prior | 0.008 |
| C6 | retained fraction of raw metrics | 0.870 (random stays random at lower depth) | retained chance-corrected skill; < 0.05 full skill counts 0 | 0.000 |
| C7 | cost score | 1.000 (random is fast) | cost x mean(C1..C6) | 0.027 |
| composite | | 0.291 | | 0.032 |

kNN for C3 is exact and BLAS-free with a stable sort (scores are bit-identical across scikit-learn 1.7 and 1.9).

Chance levels used by C6 were measured on the seeded floor (`CHANCE_F1` in `score.py`): macro-F1 0.110 (zheng_val),
0.060 (cha_ts), 0.129 (zheng_chol_ss2). The development prior for C5 is `canonical_prior.csv` (Zheng 2021
development split, canonical states).

## Frozen baseline scores (`baselines.csv`)
| baseline | composite | C1 | C2 | C3 | C4 | C5 | C6 | C7 | AUC Tex vs Tpex | memory->Tpex A / B |
|---|---|---|---|---|---|---|---|---|---|---|
| prior-random floor | 0.032 | 0.085 | 0.060 | 0.001 | 0.008 | 0.008 | 0.000 | 0.027 | 0.508 | 0.007 / 0.007 |
| marker score | 0.380 | 0.383 | 0.312 | 0.171 | 0.303 | 0.300 | 0.936 | 0.401 | 0.879 | 0.144 / 0.155 |
| Januszyk labels (kNN transfer) | 0.270 | 0.208 | 0.139 | 0.168 | 0.332 | 0.026 | 0.775 | 0.275 | 0.915 | 0.000 / 0.000 |

Controls from the brief, as measured here:
- positive: GSE286827 author Tpex vs Tex are separated by an exhaustion score (marker score AUC 0.879; Januszyk GZMB+
  neighbour fraction AUC 0.915) -- the benchmark detects a real difference;
- negative: the prior-random floor scores ~0 on every criterion and 0.032 composite;
- the Januszyk-label baseline never calls Tpex (recall 0), which is the limitation Stage 2 exists to address;
- the marker score calls only 8.2% of author Tpex cells Tpex while calling 14-16% of memory cells Tpex: the
  Tpex-vs-memory problem is open.

Stage-2 adoption threshold (hooks.adoption): complete, composite > 0.380, worst held-out macro-F1 (C2) > 0.312,
memory->Tpex <= 0.25 in pools A and B.
