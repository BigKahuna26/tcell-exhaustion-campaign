+++
id = "s2-02"
stage = 2
kind = "method"
title = "Agent B - annotation by reference mapping (ProjecTILs, SingleR, CellTypist, scANVI transfer)"
[flags]
requires_validation = true
+++
Annotate CD8 states by mapping onto reference atlases: ProjecTILs (staged human CD8 TIL and mouse TIL references), SingleR, CellTypist, and/or label transfer from the Zheng 2021 development cancers. Map every reference's states onto the canonical vocabulary in benchmarks/canonical_states.csv and declare the mapping. Respect the documented reference/benchmark overlaps (some reference samples are themselves benchmark cohorts) -- exclude them or the scorer will flag leakage.

Develop ONLY on development data: Januszyk cells with split == "development" (intermediate tier) and benchmark sets whose role is development in benchmarks/benchmark_manifest.csv (e.g. the labelled Zheng 2021 development cancers). Then run your frozen method, via `python benchmarks/run_method.py --out <files_dir>/predictions -- <your command>`, on every evaluation input in `$TCELL_DATA/benchmarks/eval/` (label-free) and write predictions in the format of benchmarks/README.md to `files_dir/predictions/`. The harness scores your predictions with the frozen scorer when you submit; you never see validation labels and you do not report your own scores. Before submitting, run `python $CAMPAIGN_REPO/benchmarks/check_predictions.py --pred <files_dir>/predictions` (label-free) until it prints `ready: true`: predictions are frozen the first time the harness scores them, and a submission whose predictions then change is refused. Fix every choice (genes, resolution, thresholds, hyperparameters) before the run; tuning on evaluation outputs is leakage. Report the baselines from benchmarks/baselines.csv next to your scores. Verdict METHOD (SUPPORTED = beats both baselines on the composite and on both held-out splits and passes all four Tpex-vs-memory floors: memory->Tpex <= 0.25 and Tpex recall minus memory->Tpex >= 0.10 in pools A and B; see benchmarks/CALIBRATION.md).
