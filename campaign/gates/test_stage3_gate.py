#!/usr/bin/env python3
"""Test suite for the Stage 3 gate, with clean-pass controls.

Why the controls come first: a suite made only of defect fixtures cannot distinguish "the gate
caught the defect" from "the gate crashed on import and exits 1 on everything". That exact
failure has shipped here before -- four gates crashed on import, every invocation exited 1, and
nine of thirteen defect tests "passed" on the crash. So every defect case is paired with clean
fixtures that MUST exit 0, one of them run under PYTHONSAFEPATH=1 (which keeps the script's own
directory off sys.path) and one against a CAMPAIGN_ROOT that is not the repository.

Each defect case also asserts WHY the gate failed, by substring. A non-zero exit for the wrong
reason is recorded as a failure.

The gate is invoked as a SUBPROCESS, never imported, so an import-time crash shows up as a
failing control rather than as a passing defect test.

Usage:
    python test_stage3_gate.py [--json report.json]
Exit code 0 if every case behaves as specified.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
GATE = os.path.join(HERE, "stage3_gate.py")
FIXTURES = os.path.join(HERE, "fixtures")
CLEAN = os.path.join(FIXTURES, "clean_pass")
BELOW = os.path.join(FIXTURES, "clean_below_bar")


def run_gate(submission, env_extra=None, args=()):
    env = dict(os.environ)
    env.pop("CAMPAIGN_ROOT", None)
    env.update(env_extra or {})
    r = subprocess.run([sys.executable, GATE, submission, *args],
                       capture_output=True, text=True, env=env)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


def copy_clean(tmp, name="submission", src=None):
    d = os.path.join(tmp, name)
    shutil.copytree(src or CLEAN, d)
    return d


def rewrite(path, fn):
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    rows = fn(rows)
    with open(path, "w", newline="") as fh:
        csv.writer(fh).writerows(rows)


def temp_root(tmp, with_thresholds=True, threshold_value=None):
    """A CAMPAIGN_ROOT outside the repository, so fixtures never write into it."""
    root = os.path.join(tmp, "root")
    os.makedirs(os.path.join(root, "benchmarks"), exist_ok=True)
    shutil.copy(os.path.join(REPO, "benchmarks", "score3_januszyk.py"),
                os.path.join(root, "benchmarks", "score3_januszyk.py"))
    dst = os.path.join(root, "benchmarks", "stage3_thresholds.csv")
    if with_thresholds:
        shutil.copy(os.path.join(REPO, "benchmarks", "stage3_thresholds.csv"), dst)
        if threshold_value is not None:
            rewrite(dst, lambda rows: [rows[0]] + [[r[0], threshold_value, r[2]] if i == 0 else r
                                                   for i, r in enumerate(rows[1:])])
    return root


# ---------------------------------------------------------------- cases
def case_clean_pass(tmp):
    return run_gate(CLEAN), 0, ""


def case_clean_pass_safepath(tmp):
    return run_gate(CLEAN, {"PYTHONSAFEPATH": "1"}), 0, ""


def case_clean_pass_external_root(tmp):
    return run_gate(CLEAN, {"CAMPAIGN_ROOT": temp_root(tmp)}), 0, ""


def case_clean_pass_chung_tables_no_reference(tmp):
    d = copy_clean(tmp)
    with open(os.path.join(d, "tf_calls.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["tf", "state", "score"]); w.writerow(["TOX", "tex_term", 1.2])
    with open(os.path.join(d, "tf_texterm_vs_trm.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["tf", "score"]); w.writerow(["TOX", 0.9])
    return run_gate(d, {"TCELL_DATA": os.path.join(tmp, "nowhere")}), 0, "not run"


def case_clean_below_bar_is_computed(tmp):
    return run_gate(BELOW), 1, "candidate(s) advance"


def case_missing_file(tmp):
    d = copy_clean(tmp)
    os.remove(os.path.join(d, "study_bias_control.csv"))
    return run_gate(d), 1, "study_bias_control.csv is missing"


def case_missing_column(tmp):
    d = copy_clean(tmp)
    p = os.path.join(d, "reproducibility.csv")
    rewrite(p, lambda rows: [[c for c in r[:-1]] for r in rows])
    return run_gate(d), 1, "missing columns"


def case_empty_table(tmp):
    d = copy_clean(tmp)
    rewrite(os.path.join(d, "regulator_calls.csv"), lambda rows: rows[:1])
    return run_gate(d), 1, "header but no rows"


def case_non_numeric(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][3] = "strong"
        return rows
    rewrite(os.path.join(d, "regulator_calls.csv"), mangle)
    return run_gate(d), 1, "not numeric"


def case_empty_numeric_cell(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][4] = ""
        return rows
    rewrite(os.path.join(d, "regulator_calls.csv"), mangle)
    return run_gate(d), 1, "is empty"


def case_duplicate_file_name(tmp):
    d = copy_clean(tmp)
    sub = os.path.join(d, "supplementary")
    os.makedirs(sub)
    shutil.copy(os.path.join(d, "regulator_calls.csv"), os.path.join(sub, "regulator_calls.csv"))
    return run_gate(d), 1, "ambiguity is a failure"


def case_self_declared_verdict(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[0].append("verdict")
        for r in rows[1:]:
            r.append("PASS")
        return rows
    rewrite(os.path.join(d, "regulator_calls.csv"), mangle)
    return run_gate(d), 1, "declares its own verdict"


def case_self_declared_verdict_in_side_file(tmp):
    d = copy_clean(tmp)
    with open(os.path.join(d, "summary_table.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["candidate_id", "composite"]); w.writerow(["CAND001", 0.9])
    return run_gate(d), 1, "declares its own verdict"


def case_missing_thresholds(tmp):
    return run_gate(CLEAN, {"CAMPAIGN_ROOT": temp_root(tmp, with_thresholds=False)}), 1, \
        "thresholds file"


def case_non_numeric_threshold(tmp):
    return run_gate(CLEAN, {"CAMPAIGN_ROOT": temp_root(tmp, threshold_value="half")}), 1, \
        "non-numeric value"


def case_orphan_candidate(tmp):
    d = copy_clean(tmp)
    with open(os.path.join(d, "reproducibility.csv"), "a", newline="") as fh:
        csv.writer(fh).writerow(["CAND999", "donor", "D09", 100, 8, 10])
    return run_gate(d), 1, "absent from regulator_calls.csv"


def case_bad_group_type(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][1] = "cohort"
        return rows
    rewrite(os.path.join(d, "reproducibility.csv"), mangle)
    return run_gate(d), 1, "group_type outside"


def case_n_called_exceeds_total(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][4] = 99
        return rows
    rewrite(os.path.join(d, "reproducibility.csv"), mangle)
    return run_gate(d), 1, "n_called > n_total"


def case_assay_outside_the_two_systems(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][7] = "Perturb_seq_LCMV"
        return rows
    rewrite(os.path.join(d, "hypotheses.csv"), mangle)
    return run_gate(d), 1, "assay outside"


def case_empty_falsifier(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][8] = ""
        return rows
    rewrite(os.path.join(d, "hypotheses.csv"), mangle)
    return run_gate(d), 1, "falsifier is empty"


def case_empty_direction_is_accepted(tmp):
    """The card REQUIRES an empty direction where evidence supports none -- it must pass.

    Found by running card s3-03 end to end: the worker followed s3-07 rule 2, left `direction`
    empty on all three rows, and the scorer raised before scoring anything (exit 1). The card,
    the brief and blocker B6 all said empty was allowed; only the scorer disagreed.
    """
    d = copy_clean(tmp)
    def mangle(rows):
        for r in rows[1:]:
            r[4] = ""
        return rows
    rewrite(os.path.join(d, "hypotheses.csv"), mangle)
    return run_gate(d), 0, ""


def case_bogus_direction_still_rejected(tmp):
    d = copy_clean(tmp)
    def mangle(rows):
        rows[1][4] = "KNOCKDOWN"
        return rows
    rewrite(os.path.join(d, "hypotheses.csv"), mangle)
    return run_gate(d), 1, "direction outside"


def case_empty_population_confidence(tmp):
    """s3-07 rule 4 says the two confidences must not be collapsed; neither was validated."""
    d = copy_clean(tmp)
    hdr = open(os.path.join(d, "hypotheses.csv")).readline().strip().split(",")
    i = hdr.index("population_confidence")
    def mangle(rows):
        rows[1][i] = ""
        return rows
    rewrite(os.path.join(d, "hypotheses.csv"), mangle)
    return run_gate(d), 1, "population_confidence is empty"


def case_criterion_marked_not_applicable(tmp):
    """All five J criteria are NA_FORBIDDEN: absent evidence fails, it does not skip."""
    d = copy_clean(tmp)
    path = os.path.join(d, "annotation_stability.csv")
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    with open(path, "w", newline="") as fh:
        csv.writer(fh).writerow(rows[0])          # header only: no stability evidence at all
    return run_gate(d), 1, ""


def case_duplicate_candidate_id(tmp):
    d = copy_clean(tmp)
    with open(os.path.join(d, "regulator_calls.csv"), "a", newline="") as fh:
        csv.writer(fh).writerow(["CAND001", "TOX", "tex_term", 1.1, 0.01])
    return run_gate(d), 1, "duplicate candidate_id"


def case_missing_submission_dir(tmp):
    return run_gate(os.path.join(tmp, "does_not_exist")), 1, "does not exist"


def case_same_donor_counted_twice(tmp):
    """One patient contributing through two studies must not count as two donors.

    The scorer counted ROWS of reproducibility.csv, so a repeated donor id inflated apparent
    independent replication: five rows carrying P1, P1, P2, P3, P4 is four patients and used to
    clear the five-donor bar. Multiple contrasts or reference datasets drawn from the same
    patients are sensitivity checks, not replication, and the patients count once.
    """
    d = copy_clean(tmp)
    path = os.path.join(d, "reproducibility.csv")
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    hdr, body = rows[0], rows[1:]
    gt_i, grp_i = hdr.index("group_type"), hdr.index("group")
    donor = [r for r in body if r[gt_i] == "donor"]
    if not donor:
        raise AssertionError("fixture has no donor rows; the case would not test anything")
    dup = list(donor[0])
    dup[grp_i] = donor[-1][grp_i]          # repeat an existing donor id
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(hdr)
        w.writerows(body + [dup])
    return run_gate(d), 1, "more than once"


CASES = [
    ("CONTROL clean_pass exits 0", case_clean_pass),
    ("CONTROL clean_pass under PYTHONSAFEPATH=1", case_clean_pass_safepath),
    ("CONTROL clean_pass with an external CAMPAIGN_ROOT", case_clean_pass_external_root),
    ("CONTROL Chung tables present, no reference: still passes", case_clean_pass_chung_tables_no_reference),
    ("CONTROL clean_below_bar fails on the advancement count", case_clean_below_bar_is_computed),
    ("DEFECT missing required file", case_missing_file),
    ("DEFECT missing required column", case_missing_column),
    ("DEFECT empty table (header only)", case_empty_table),
    ("DEFECT non-numeric value in a numeric column", case_non_numeric),
    ("DEFECT empty cell in a numeric column", case_empty_numeric_cell),
    ("DEFECT two files with the same required name", case_duplicate_file_name),
    ("DEFECT self-declared verdict column", case_self_declared_verdict),
    ("DEFECT self-declared verdict in a side CSV", case_self_declared_verdict_in_side_file),
    ("DEFECT thresholds file missing", case_missing_thresholds),
    ("DEFECT threshold value non-numeric", case_non_numeric_threshold),
    ("DEFECT candidate_id absent from regulator_calls", case_orphan_candidate),
    ("DEFECT group_type outside the vocabulary", case_bad_group_type),
    ("DEFECT n_called greater than n_total", case_n_called_exceeds_total),
    ("DEFECT assay outside the two in vitro systems", case_assay_outside_the_two_systems),
    ("DEFECT empty falsifier", case_empty_falsifier),
    ("DEFECT duplicate candidate_id", case_duplicate_candidate_id),
    ("DEFECT submission directory does not exist", case_missing_submission_dir),
    ("DEFECT same donor counted twice as independent replication", case_same_donor_counted_twice),
    ("CONTROL empty direction (card s3-07 rule 2) is accepted", case_empty_direction_is_accepted),
    ("DEFECT direction outside the vocabulary", case_bogus_direction_still_rejected),
    ("DEFECT population_confidence left empty", case_empty_population_confidence),
    ("DEFECT annotation_stability evidence absent entirely", case_criterion_marked_not_applicable),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    if not os.path.isdir(CLEAN):
        sys.exit("fixtures are missing; run python %s" % os.path.join(FIXTURES, "make_fixtures.py"))

    results, bad = [], 0
    for name, fn in CASES:
        tmp = tempfile.mkdtemp(prefix="gate3_test_")
        try:
            (code, out), want_code, want_text = fn(tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        ok_code = code == want_code
        ok_text = (want_text in out) if want_text else True
        ok = ok_code and ok_text
        bad += (not ok)
        results.append({"case": name, "exit_code": code, "expected_exit": want_code,
                        "expected_reason": want_text, "reason_found": ok_text, "passed": ok,
                        "output_head": out.strip().splitlines()[:1]})
        print("%-4s %-58s exit %d (want %d)%s" % ("ok" if ok else "FAIL", name, code, want_code,
                                                  "" if ok_text else "  REASON NOT FOUND: %r" % want_text))
        if not ok:
            print("     ", out.strip()[:400].replace("\n", "\n      "))

    n_controls = sum(1 for n, _ in CASES if n.startswith("CONTROL"))
    print("\n%d/%d cases behaved as specified (%d clean-pass controls, %d defect fixtures)"
          % (len(CASES) - bad, len(CASES), n_controls, len(CASES) - n_controls))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump({"n_cases": len(CASES), "n_failed": bad, "n_controls": n_controls,
                       "results": results}, fh, indent=2)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
