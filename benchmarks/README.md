# Benchmark contract (Stage 2)

The yardstick is fixed **before** the campaign runs. `score.py`, `benchmark_manifest.csv`,
`canonical_states.csv` and the split file are hashed into the campaign state at `init`.

## What a method receives
Label-free evaluation inputs in `$TCELL_DATA/benchmarks/eval/<set_id>.h5ad` (raw counts; `obs`
carries cell id, donor/sample/study/cancer/tissue only). Labels for these sets are sealed under
`$TCELL_DATA/benchmarks/_sealed/` and are read **only** by `score.py`. Reading `_sealed` from a
method or worker script is leakage; the submit hook rejects scripts that reference it.

Development data a method MAY train/tune on: Januszyk cells with `split == "development"`, and
benchmark sets whose `role` is `development` in `benchmark_manifest.csv` (with labels).

## What a method returns
One file per evaluation set, `predictions/<set_id>.parquet` (or `.csv.gz`), rows = cells, with
`cell_id` plus ANY of:
- `state`: one canonical state from `canonical_states.csv` (discrete call);
- `p_<state>`: probabilities over canonical states (rows sum to 1; enables calibration/uncertainty);
- `tex_score`: continuous position on the progenitor -> terminal exhaustion axis (higher = more terminal).
Optionally `predictions/<set_id>_embedding.npy` (n_cells x d, row order = the eval h5ad) for the
biological-conservation criterion, and `predictions/run_record.json` written by
`python benchmarks/run_method.py --out predictions -- <command>` for the compute criterion.
A composite needs all seven criteria, i.e. `state`, `p_<state>` and `tex_score` for every set, both
embeddings (januszyk_heldout, cha_all) and the run record.

Check the format without labels: `python benchmarks/check_predictions.py --pred <dir>` prints `ready: true`
when the scorer will accept every file. The harness freezes predictions (a fingerprint of `predictions/`)
the first time it scores them; a later submission with different predictions is refused.

## The seven criteria (from the campaign brief)
| # | criterion | measured on | metric |
|---|---|---|---|
| 1 | accuracy against independently annotated references | held-out reference cancers/donors | macro-F1 and balanced accuracy over canonical states present |
| 2 | generalisation to held-out donors, studies, cancer types | held-out sets vs development cross-validation | held-out score and dev-minus-held-out gap |
| 3 | biological variation preserved after batch correction | Januszyk held-out studies (embedding) | label silhouette / kNN purity vs study mixing |
| 4 | progenitor exhaustion vs memory/effector | author Tpex vs Tex; Tpex pooled with memory | AUC(tex_score), Tpex/Tex sensitivity, memory->Tpex false-call rate |
| 5 | rare states and calibrated uncertainty | held-out references | recall on rare canonical states; expected calibration error |
| 6 | robustness to sequencing depth | binomially thinned copies (50%, 25%) | retained fraction of criterion 1 and 4 metrics |
| 7 | computational efficiency | run_record.json | wall time and peak memory |

Hard floors for adoption (brief, Stage 2 hit): beat the Januszyk-label baseline AND the marker-score
baseline on the composite and on each held-out split, and call <= 25% of conventional memory cells
`tpex` in the memory-dilution set. Baseline and floor (shuffled) scores are in `baselines.csv`.

## Label files stay out of this repository
`memory_dilution_pools.csv` (pools A/B/C for criterion C4, md5 ec7aaecf65221e114c667c42a18deff9) carries the true
class of 44,118 validation cells, so it lives only at `$TCELL_DATA/benchmarks/memory_dilution_pools.csv`, next to the
sealed truth table. `fetch/make_memory_dilution_pools.py` regenerates it (seed 20261207); `build_eval_sets.py` reads it
from `$TCELL_DATA`. Campaign agents never open it (the submit hook refuses any script that names it).
