"""Campaign hooks, loaded by harness/cli.py (campaign.toml: hooks = "hooks.py").

on_worker_submit(task, payload, files_dir, task_dir) -> list of problems (empty = accept)
  * stage >= 2: no worker script may read sealed labels or validation-role benchmark files (leakage guard);
  * kind == "method": the frozen files must still match the hashes stamped at init; predictions/ must exist;
    benchmarks/score.py is run on them and score.json is written next to the result; the worker's verdict must
    agree with the frozen adoption rule (SUPPORTED only if adopted). A disagreement is returned as a problem that
    shows the scores, so the worker learns its score only by submitting, never by tuning against it.
gate_plugin(campaign, stage, accepted_tasks) -> list of problems
  * stage 2: every accepted method task carries a score.json produced by the frozen scorer.
"""
import glob, hashlib, json, os, re, subprocess, sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FORBIDDEN = [r"_sealed", r"truth\w*\.csv", r"GSE156728_CD8T_validation", r"GSE286827_TumorSpecific", r"GSE286827_CD8T_all",
             r"GSE266919_CD8T", r"memory_dilution_pools"]


def _sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def _leaks(files_dir):
    hits = []
    for p in glob.glob(os.path.join(files_dir, "**", "*"), recursive=True):
        if os.path.isfile(p) and p.endswith((".py", ".R", ".r", ".ipynb", ".sh", ".jl")):
            txt = open(p, errors="ignore").read()
            for pat in FORBIDDEN:
                if re.search(pat, txt):
                    hits.append("%s references %s" % (os.path.relpath(p, files_dir), pat))
    return hits


def _baselines():
    p = os.path.join(REPO, "benchmarks", "baselines.csv")
    import csv
    return list(csv.DictReader(open(p)))


def adoption(score):
    """Frozen Stage-2 hit rule (brief): complete, composite and worst held-out group above every baseline, floors pass."""
    if not score.get("complete"):
        return False, "incomplete: criteria assessed %s" % score.get("criteria_assessed")
    bl = _baselines()
    best_comp = max(float(b["composite"]) for b in bl); best_c2 = max(float(b["C2"]) for b in bl)
    c2 = score["criteria"]["C2"]["value"]; floors = all(score.get("floors", {}).values())
    ok = score["composite"] > best_comp and c2 > best_c2 and floors
    return ok, "composite %.4f vs best baseline %.4f; worst held-out macro-F1 %.4f vs %.4f; floors %s" % (
        score["composite"], best_comp, c2, best_c2, score.get("floors"))


def on_worker_submit(task, payload, files_dir, task_dir):
    # Stage 1 reproduces papers and may read every staged file (s1-06 reproduces Zheng 2021 across all cancers).
    # From Stage 2 on, workers develop methods and findings: validation data is for the scorer and validators only.
    problems = ["leakage: " + h for h in _leaks(files_dir)] if int(task.get("stage", 1)) >= 2 else []
    if task.get("kind") != "method" or problems:
        return problems
    cfg = json.load(open(os.path.join(os.path.dirname(os.path.dirname(str(task_dir))), "config.json")))
    for key, rel in (("scorer_sha256", "benchmarks/score.py"), ("canonical_states_sha256", "benchmarks/canonical_states.csv"),
                     ("benchmark_manifest_sha256", "benchmarks/benchmark_manifest.csv"), ("split_sha256", "data/januszyk_split_v1.csv")):
        want = cfg.get("hashes", {}).get(key)
        if want and _sha(os.path.join(REPO, rel)) != want:
            problems.append("frozen file %s changed since init (sha256 mismatch) -- results cannot be scored" % rel)
    pred = os.path.join(files_dir, "predictions")
    if not os.path.isdir(pred):
        return problems + ["method task without files_dir/predictions/ (see benchmarks/README.md)"]
    if problems:
        return problems
    # Predictions are frozen the first time they are scored: a resubmission may correct the verdict or the text,
    # never the predictions (otherwise the revealed scores could be used for tuning). A new method is a follow-up.
    fp = hashlib.sha256()
    for p in sorted(glob.glob(os.path.join(pred, "**", "*"), recursive=True)):
        if os.path.isfile(p) and os.path.basename(p) != "run_record.json":
            fp.update(os.path.relpath(p, pred).encode()); fp.update(_sha(p).encode())
    fp = fp.hexdigest()
    frozen = os.path.join(str(task_dir), "predictions_frozen.sha256")
    if os.path.exists(frozen):
        if open(frozen).read().strip() != fp:
            return ["predictions changed after the frozen scorer had scored them (fingerprint %s != %s); "
                    "a changed method is a new task: propose it as a follow-up" % (fp[:12], open(frozen).read()[:12])]
    out = os.path.join(str(task_dir), "score.json")
    r = subprocess.run([sys.executable, os.path.join(REPO, "benchmarks", "score.py"), "--pred", pred,
                        "--data", os.environ.get("TCELL_DATA", ""), "--out", out], capture_output=True, text=True)
    if r.returncode != 0:
        return ["scorer failed: " + (r.stderr or r.stdout)[-800:]]
    if not os.path.exists(frozen):
        open(frozen, "w").write(fp)  # frozen only once scores exist
    score = json.load(open(out))
    json.dump(score, open(os.path.join(files_dir, "score.json"), "w"), indent=1)
    bad_cov = {k: v for k, v in score["coverage"].items() if v != "ok"}
    adopted, why = adoption(score)
    outcome = (payload.get("verdict") or {}).get("outcome")
    summary = {k: (round(v["value"], 4) if v.get("value") is not None else None) for k, v in score["criteria"].items()}
    if adopted and outcome != "SUPPORTED":
        problems.append("frozen scorer ADOPTS this method (%s) but verdict.outcome is %r; scores %s" % (why, outcome, summary))
    if not adopted and outcome == "SUPPORTED":
        problems.append("frozen scorer does NOT adopt this method (%s) but verdict.outcome is SUPPORTED; scores %s; "
                        "missing predictions: %s" % (why, summary, bad_cov))
    return problems


def gate_plugin(campaign, stage, accepted):
    if stage != 2:
        return []
    want = campaign.config.get("hashes", {}).get("scorer_sha256")
    p = []
    for t in accepted:
        if t["kind"] != "method":
            continue
        s = os.path.join(str(campaign.tdir(t["id"])), "score.json")
        if not os.path.exists(s):
            p.append("%s has no score.json" % t["id"]); continue
        if want and json.load(open(s)).get("scorer_sha256") != want:
            p.append("%s was scored with a different scorer" % t["id"])
    return p
