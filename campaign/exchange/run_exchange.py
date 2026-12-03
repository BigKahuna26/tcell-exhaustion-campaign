#!/usr/bin/env python
"""Run the whole split-versus-continuum exchange end to end.

This is the sequence that produced SUPERVISOR_EXCHANGE.md. Every step is a separate script with
its own inputs and outputs, so any one of them can be re-run or replaced by an agent on the day;
this driver only fixes the ORDER, which is load-bearing in two places:

  * the commission is written BEFORE the discriminating tests run, and the tests refuse to run
    against a commission whose hash has changed;
  * the resolution is computed from the raw test values by a separate step, so no worker ever
    declares its own verdict.

Usage:
    python run_exchange.py --h5ad $TCELL_DATA/benchmarks/GSE156728/GSE156728_CD8T_development.h5ad \
                           --out ./exchange_run
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def run(script, *args):
    cmd = [sys.executable, os.path.join(HERE, script), *[str(a) for a in args]]
    print("\n$ " + " ".join(cmd), flush=True)
    r = subprocess.run(cmd)
    if r.returncode != 0:
        raise SystemExit("%s failed with exit %d" % (script, r.returncode))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", default="exchange_run")
    a = ap.parse_args()
    o = os.path.abspath(a.out)
    os.makedirs(o, exist_ok=True)
    prep = os.path.join(o, "prep_tex_compartment.h5ad")
    prep2 = os.path.join(o, "prep_r2_donor_centred.h5ad")

    sys.path.insert(0, HERE)
    import exchange_common as ec
    if not os.path.exists(prep):
        print("preparing the shared embedding ...", flush=True)
        ec.prepare_compartment(a.h5ad, prep, extra_clusters=ec.EFFECTOR_COMPARTMENT)

    # round 1: two workers, same cells, same embedding, different model classes
    run("worker_a_split.py", "--prep", prep, "--out", os.path.join(o, "worker_a"))
    run("worker_b_continuum.py", "--prep", prep, "--out", os.path.join(o, "worker_b"))

    # the supervisor: per-cell comparison, its own checks, a re-run, and the commission
    run("supervisor_compare.py", "--a", os.path.join(o, "worker_a"), "--b", os.path.join(o, "worker_b"),
        "--prep", prep, "--out", os.path.join(o, "supervisor_r1"),
        "--task-id", "s2-07a", "--followup-id", "s2-07a-F1")

    # the commissioned follow-up, then the rule applied to its raw values
    run("discriminating_tests.py", "--prep", prep, "--assignments", os.path.join(o, "worker_a"),
        "--commission", os.path.join(o, "supervisor_r1", "commission.json"),
        "--out", os.path.join(o, "followup_F1"))
    run("supervisor_resolve.py", "--commission", os.path.join(o, "supervisor_r1", "commission.json"),
        "--tests", os.path.join(o, "followup_F1", "discriminating_tests.json"),
        "--out", os.path.join(o, "followup_F1", "resolution_round1.json"))

    # the revision, the same tests on it, and the same rule
    run("worker_a_revision.py", "--stage", "refit", "--prep", prep,
        "--previous", os.path.join(o, "worker_a"),
        "--resolution", os.path.join(o, "followup_F1", "resolution_round1.json"),
        "--out", os.path.join(o, "worker_a_r2"), "--prep-out", prep2)
    run("worker_b_continuum.py", "--prep", prep2, "--out", os.path.join(o, "worker_b_r2"))
    run("discriminating_tests.py", "--prep", prep2, "--assignments", os.path.join(o, "worker_a_r2"),
        "--commission", os.path.join(o, "supervisor_r1", "commission.json"),
        "--out", os.path.join(o, "followup_F2_after_revision"))
    run("supervisor_compare.py", "--a", os.path.join(o, "worker_a_r2"), "--b", os.path.join(o, "worker_b_r2"),
        "--prep", prep2, "--out", os.path.join(o, "supervisor_r2"),
        "--task-id", "s2-07a", "--followup-id", "s2-07a-F2",
        "--rerun-script", os.path.join(HERE, "worker_a_revision.py"), "--rerun-prep", prep,
        "--rerun-extra", "--stage refit --previous %s --resolution %s --prep-out {out}/prep_rerun.h5ad"
        % (os.path.join(o, "worker_a"), os.path.join(o, "followup_F1", "resolution_round1.json")))
    run("supervisor_resolve.py", "--commission", os.path.join(o, "supervisor_r1", "commission.json"),
        "--tests", os.path.join(o, "followup_F2_after_revision", "discriminating_tests.json"),
        "--previous-resolution", os.path.join(o, "followup_F1", "resolution_round1.json"),
        "--out", os.path.join(o, "followup_F2_after_revision", "resolution_round2.json"))

    # the final annotation: the uncertainty is carried, not resolved by fiat
    run("worker_a_revision.py", "--stage", "finalise", "--prep", prep2,
        "--previous", os.path.join(o, "worker_a_r2"),
        "--resolution", os.path.join(o, "followup_F2_after_revision", "resolution_round2.json"),
        "--out", os.path.join(o, "worker_a_final"))
    print("\nexchange complete; artefacts under", o)


if __name__ == "__main__":
    main()
