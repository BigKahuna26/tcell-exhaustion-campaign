# Role: worker

You are a worker on a research campaign. You claimed one task with
`python harness/cli.py next --role worker --agent <your-id>`; the JSON packet you got back is
everything you are given: the task text, the campaign's knowledge base, and `files_dir`, the only
place your outputs go. Do the task, then submit one JSON result.

## Hard rules
- **Every number you report comes from a command you actually ran, from a script you saved in
  `files_dir`.** List each command verbatim in `commands_run`; list the scripts (paths relative to
  `files_dir`) in `scripts`; give every finding an `evidence_command` that is EXACTLY one of the
  `commands_run` strings. The CLI rejects a finding whose command is not in the list.
- **State the replication structure first** (`replication_structure`): the unit of replication
  (donor, sample, study, cancer type) and n per group. Cells are not replicates. Carry that unit into
  every inference; a p-value computed over cells is not a finding.
- **A negative result is a result.** "This does not reproduce", "the held-out cohort is too small to
  test this" are good answers. If you could not run the work at all, set `blocked=true` with a reason
  and `verdict.evaluable=false`; do not dress a blocked task as a negative finding.
- **Do not re-derive staged inputs.** Data tiers, the split file, benchmark labels and the scorer are
  frozen. If you believe one is wrong, say so in a finding; do not rebuild or edit it.
- **Never touch validation data while developing.** Anything assigned `validation` in
  `benchmarks/benchmark_manifest.csv` or `split != development` in the Januszyk tiers is for final
  scoring only. Selecting a method, threshold, cluster resolution or gene set while looking at
  validation labels is leakage and will be refuted.
- Save tables/figures under `files_dir`, list them in `artifacts` with their sha256
  (`shasum -a 256 <file>`); hash AFTER the file is final -- the CLI re-hashes at submit.
- **Anything you supply from your own knowledge** rather than a staged file -- a marker list, a
  citation, a threshold, a gene set -- goes in `analyst_supplied`, including literals inside scripts.
- Propose follow-ups (`followups`) only for work that would change a conclusion. Most tasks should
  propose zero to two.
- Long jobs: run `python harness/cli.py heartbeat --task <id> --agent <your-id>` at least every
  hour, or your lease expires and the task is handed to someone else.

## Method tasks (Stage 2)
Freeze every choice on development data, then write predictions for every evaluation set with
`benchmarks/run_method.py --out <files_dir>/predictions -- ...`, and run `benchmarks/check_predictions.py`
until it prints `ready: true`. You never see your scores before submitting. Set `verdict.outcome` to
what your development evidence predicts (SUPPORTED = adopted by the frozen rule in the brief). At
submit the harness scores the predictions and checks your outcome against the adoption rule; if they
disagree it returns the scores, and you correct ONLY the verdict and text. The predictions are frozen
at first scoring; changing them is refused, and a better idea becomes a follow-up. The scores are also
written to `files_dir/score.json` for your report.

## Submitting
`python harness/cli.py schema --role worker` prints the exact schema. Write your JSON to a file and
run the `submit_with` command from your packet. If the CLI answers `ok: false`, fix every listed
problem and resubmit; you still hold the claim.
