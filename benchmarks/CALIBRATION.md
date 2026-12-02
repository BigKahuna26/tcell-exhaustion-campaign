# Scorer calibration (done once, before freezing; no campaign method had run)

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
