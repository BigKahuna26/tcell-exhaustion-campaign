#!/usr/bin/env python3
"""Stage 3 gate: does a regulatory-discovery submission advance?

A gate COMPUTES its verdict. It never reads one. Everything the submission supplies is a raw
value; PASS/FAIL comes from `benchmarks/score3_januszyk.py` applied to those values, with the
thresholds read from `benchmarks/stage3_thresholds.csv`.

What decides advancement (campaign steering, Dec 2026): reproducibility INSIDE the Januszyk data
-- across tumour types, donors and studies -- survival of dropping the genes that defined the
subset, survival of the study-bias control, and stability when the annotation changes. Agreement
with Chung et al.'s mouse TF lists is computed when the files for it are present and reported as
ONE DIAGNOSTIC LINE; it cannot pass or fail anything. The same applies to the frozen Stage 2
composite: a diagnostic, not the decision.

Fail-closed conditions -- any of these is a FAIL, never a warning:
  * the submission directory does not exist
  * a required file is missing, has a missing column, or has a header with no rows
  * a value in a numeric column is empty or non-numeric
  * two files with the same required name exist anywhere under the submission (ambiguity is a
    failure: the gate must not choose which one to score)
  * any CSV carries a self-declared verdict column (verdict, pass, passed, advance, composite...)
  * the thresholds file is missing, empty or non-numeric
  * the scorer raises

Usage:
    python stage3_gate.py SUBMISSION_DIR [--out gate3.json] [--quiet]

Environment:
    CAMPAIGN_ROOT   repository root to read benchmarks/ from (default: this file's repo).
                    Lets the test suite run against fixtures without writing into the repo.
    TCELL_DATA      staged data root; only used to find the optional Chung reference.

Exit code: 0 if the gate PASSES, 1 otherwise.
"""
# --- sys.path bootstrap, first thing: PYTHONSAFEPATH keeps this file's directory off sys.path,
# --- and CAMPAIGN_ROOT may point the gate at a different tree than the one it lives in.
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN_ROOT = os.path.abspath(os.environ.get("CAMPAIGN_ROOT")
                                or os.path.dirname(os.path.dirname(_HERE)))
for _p in (_HERE, os.path.join(CAMPAIGN_ROOT, "benchmarks")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import argparse  # noqa: E402
import csv  # noqa: E402
import glob  # noqa: E402
import json  # noqa: E402

GATE_VERSION = "stage3-gate 1.0"

# A worker reports values; a reviewer computes conclusions. A column that states the answer is
# rejected outright rather than ignored, because ignoring it lets the habit survive.
VERDICT_COLUMNS = {"verdict", "pass", "passed", "fail", "failed", "advance", "advances",
                   "advancement", "outcome", "composite", "score3_composite", "gate_result",
                   "decision", "supported", "conclusion", "status"}

EXPRESSION_Z_BASELINE_COMPOSITE = 0.4869   # benchmarks/stage3_baselines.csv, diagnostic only


class GateFail(Exception):
    pass


def _thresholds_path():
    return os.path.join(CAMPAIGN_ROOT, "benchmarks", "stage3_thresholds.csv")


def check_unambiguous(submission_dir, required_names):
    """Exactly one file per required name anywhere under the submission. Two is a failure."""
    problems = []
    for name in required_names:
        hits = sorted(glob.glob(os.path.join(submission_dir, "**", name), recursive=True))
        if len(hits) > 1:
            problems.append("%d files named %s under the submission (%s); which one is the "
                            "submission is ambiguous, and ambiguity is a failure"
                            % (len(hits), name, ", ".join(os.path.relpath(h, submission_dir)
                                                          for h in hits[:4])))
    return problems


def check_no_self_declared_verdict(submission_dir):
    """No CSV anywhere in the submission may carry a column that states the answer."""
    problems = []
    for p in sorted(glob.glob(os.path.join(submission_dir, "**", "*.csv"), recursive=True)):
        try:
            with open(p, newline="") as fh:
                cols = next(csv.reader(fh), [])
        except OSError as exc:
            problems.append("%s cannot be read: %s" % (os.path.relpath(p, submission_dir), exc))
            continue
        bad = sorted({c.strip().lower() for c in cols} & VERDICT_COLUMNS)
        if bad:
            problems.append("%s declares its own verdict in column(s) %s; the gate computes the "
                            "verdict from raw values and refuses a submission that states one"
                            % (os.path.relpath(p, submission_dir), bad))
    return problems


def chung_diagnostic(submission_dir, reference=None):
    """Optional, non-gating. Chung's TF tables check that the implementation is wired correctly."""
    out = {"gating": False,
           "why": "campaign steering: Chung et al. is a wiring check, not the Stage 3 score"}
    ref = reference or os.path.join(os.environ.get("TCELL_DATA", ""), "reference",
                                    "chung_tf_reference.csv")
    needed = [os.path.join(submission_dir, n) for n in ("tf_calls.csv", "tf_texterm_vs_trm.csv")]
    if not all(os.path.exists(n) for n in needed):
        out["status"] = "not run: the submission has no Chung-format TF tables"
        return out
    if not os.path.exists(ref):
        out["status"] = "not run: reference %s not found" % ref
        return out
    try:
        import score3
        res = score3.score(submission_dir, ref, None)
        out.update({"status": "computed", "chung_composite": res["composite"],
                    "expression_z_baseline_composite": EXPRESSION_Z_BASELINE_COMPOSITE,
                    "c1_recovery": res["criteria"]["C1"].get("value"),
                    "line": "Chung recovery composite %.4f (expression_z baseline %.4f) -- "
                            "diagnostic only, not part of the decision"
                            % (res["composite"], EXPRESSION_Z_BASELINE_COMPOSITE)})
    except Exception as exc:                                       # noqa: BLE001
        out["status"] = "not run: %s" % exc
    return out


def evaluate(submission_dir, thresholds=None, chung_reference=None):
    """Return the gate record. Raises GateFail only for conditions that make scoring impossible."""
    import score3_januszyk as sc

    record = {"gate": GATE_VERSION, "campaign_root": CAMPAIGN_ROOT,
              "submission_dir": os.path.abspath(submission_dir), "problems": []}
    if not os.path.isdir(submission_dir):
        record["problems"].append("submission directory %s does not exist" % submission_dir)
        record["score"] = None
        record["chung_diagnostic"] = {"gating": False, "status": "not run: no submission directory"}
        record["passed"] = False
        return record

    record["problems"] += check_unambiguous(submission_dir, sc.REQUIRED_FILES)
    record["problems"] += check_no_self_declared_verdict(submission_dir)

    tp = thresholds or _thresholds_path()
    try:
        record["score"] = sc.score(submission_dir, tp)
    except sc.ScoringError as exc:
        record["problems"].append(str(exc))
        record["score"] = None
    except Exception as exc:                                       # noqa: BLE001
        record["problems"].append("scorer raised %s: %s" % (type(exc).__name__, exc))
        record["score"] = None

    record["chung_diagnostic"] = chung_diagnostic(submission_dir, chung_reference)
    s = record.get("score")
    record["passed"] = bool(s and s.get("passed") and not record["problems"])
    if s and not s.get("passed") and not record["problems"]:
        record["problems"].append(
            "%d candidate(s) advance; %d required. Advancement needs all five Januszyk-internal "
            "criteria: %s" % (s["n_advancing"], int(s["thresholds"]["min_advancing_candidates"]),
                              s["decision_basis"]))
        if s.get("advancing_without_a_testable_hypothesis"):
            record["problems"].append(
                "advancing candidates without a testable hypothesis: %s"
                % s["advancing_without_a_testable_hypothesis"])
    return record


def gate_plugin(campaign, stage, accepted):
    """Hook shape used by harness/cli.py gate: returns a list of problems ([] = pass)."""
    if stage != 3:
        return []
    problems = []
    for t in accepted:
        d = os.path.join(str(campaign.tdir(t["id"])), "files")
        if not os.path.isdir(d):
            problems.append("%s has no files directory" % t["id"])
            continue
        if not os.path.exists(os.path.join(d, "regulator_calls.csv")):
            continue                      # not a discovery submission; other gates cover it
        rec = evaluate(d)
        problems += ["%s: %s" % (t["id"], p) for p in rec["problems"]]
    return problems


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("submission_dir")
    ap.add_argument("--out", default=None)
    ap.add_argument("--thresholds", default=None)
    ap.add_argument("--chung-reference", default=None)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    rec = evaluate(a.submission_dir, a.thresholds, a.chung_reference)
    if a.out:
        with open(a.out, "w") as fh:
            json.dump(rec, fh, indent=2)
    if not a.quiet:
        s = rec.get("score") or {}
        print(json.dumps({"passed": rec["passed"],
                          "n_candidates": s.get("n_candidates"),
                          "n_advancing": s.get("n_advancing"),
                          "advancing": s.get("advancing_candidates"),
                          "problems": rec["problems"],
                          "chung_diagnostic": rec["chung_diagnostic"].get(
                              "line", rec["chung_diagnostic"].get("status"))}, indent=2))
    return 0 if rec["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
