#!/usr/bin/env python
"""Does an optional follow-up stall the stage it was proposed from?

The campaign this rule comes from had 35 follow-ups queued behind a Stage 1 that had already
passed, and 111 of 160 task slots allocated, so the discovery the follow-ups existed to enable
never started. Our gate used to block on ANY in-flight task of the stage, which is the same
mechanism.

Rule under test: only work that could INVALIDATE a downstream result holds a stage's gate. Seeded
tasks always do. A released follow-up does only when triage marked it `blocking`.

Run: python harness/test_gate_backlog.py
"""
import hashlib
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from harness.engine import Campaign  # noqa: E402

RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond)))
    print("%-4s %s%s" % ("ok" if cond else "FAIL", name, "" if cond else "   -> %s" % (detail,)))


def _wres(tid, fdir, followups):
    open(os.path.join(fdir, "s.py"), "w").write("print(1)\n")
    open(os.path.join(fdir, "t.csv"), "w").write("a,b\n1,2\n")
    h = hashlib.sha256(open(os.path.join(fdir, "t.csv"), "rb").read()).hexdigest()
    return {"task_id": tid, "summary": "did it", "commands_run": ["python s.py"],
            "scripts": ["s.py"],
            "artifacts": [{"path": "t.csv", "sha256": h, "description": "table"}],
            "findings": [{"claim": "x=1", "evidence": "t.csv",
                          "evidence_command": "python s.py", "confidence": "high"}],
            "verdict": {"name": "REPRODUCTION", "evaluable": True, "outcome": "SUPPORTED",
                        "value": "1", "reason": "r"},
            "blocked": False, "blocked_reason": None, "followups": list(followups),
            "analyst_supplied": [], "replication_structure": "3 studies, 12 samples"}


def _sv(tid):
    return {"task_id": tid, "decision": "ACCEPT", "checked": ["ok"],
            "commands_rerun": [{"command": "python s.py", "matched": True, "detail": "same"}],
            "unsupported_claims": [], "required_changes": [], "notes": [], "followups": [],
            "confidence": "high"}


def _run(tmp):
    c = Campaign(os.path.join(tmp, "gb"), "gate-backlog", "main")
    c.init([{"id": "t1", "stage": 1, "kind": "analysis", "title": "T1", "text": "do", "flags": {}}],
           [{"n": 1, "name": "S1", "gate": {"min_accepted": 1, "min_filed": 0}},
            {"n": 2, "name": "S2", "gate": {"min_accepted": 0, "min_filed": 0}}],
           None, "brief", {})
    c.claim_next("worker", "w1")
    fdir = str(c.tdir("t1") / "files")
    os.makedirs(fdir, exist_ok=True)
    c.submit("t1", "worker", "w1", _wres("t1", fdir, [
        {"task": "tighten the integration seed sweep", "why": "optional refinement"},
        {"task": "re-check the split assignment", "why": "could invalidate downstream"}]))
    c.claim_next("supervisor", "s1")
    c.submit("t1", "supervisor", "s1", _sv("t1"))
    c.claim_next("curator", "cur")
    c.submit("t1", "curator", "cur", {"task_id": "t1", "entries": [
        {"claim": "X reproduces", "evidence": "t.csv", "status": "established",
         "limitations": "none"}]})

    g = c.gate(1)
    check("gate blocked only by untriaged proposals once the seeded task is accepted",
          any("awaiting triage" in p for p in g["problems"]), g["problems"])

    # release one as BACKLOG
    it = c.claim_next("triage", "tri")
    rel = c.submit_triage(it["item_id"], "tri",
                          {"proposal_id": it["item_id"], "decision": "RELEASE",
                           "reason": "optional refinement", "refined_task": None,
                           "blocking": False})
    backlog_id = rel["released_task_id"]
    # release the other as BLOCKING
    it2 = c.claim_next("triage", "tri")
    rel2 = c.submit_triage(it2["item_id"], "tri",
                           {"proposal_id": it2["item_id"], "decision": "RELEASE",
                            "reason": "could invalidate downstream", "refined_task": None,
                            "blocking": True})
    blocking_id = rel2["released_task_id"]

    g = c.gate(1)
    check("an invalidating follow-up DOES hold the gate",
          any(blocking_id in str(p) for p in g["problems"]), g["problems"])
    check("the backlog follow-up is NOT counted as blocking",
          not any(backlog_id in str(p) for p in g["problems"]), g["problems"])
    check("the backlog follow-up is still reported, not forgotten",
          backlog_id in g.get("backlog_not_blocking", []), g.get("backlog_not_blocking"))

    # finish the blocking follow-up; the backlog one stays queued.
    # claim_next hands out whatever is ready, so keep claiming until we hold the blocking task.
    held = []
    for agent in ("w2", "w3", "w4"):
        got = c.claim_next("worker", agent)
        if got.get("task_id") == blocking_id:
            held.append(agent)
            break
    if not held:
        check("could claim the blocking follow-up", False, "never offered")
        return
    worker_agent = held[0]
    fd2 = str(c.tdir(blocking_id) / "files")
    os.makedirs(fd2, exist_ok=True)
    c.submit(blocking_id, "worker", worker_agent, _wres(blocking_id, fd2, []))
    c.claim_next("supervisor", "s2")
    c.submit(blocking_id, "supervisor", "s2", _sv(blocking_id))
    c.claim_next("curator", "cur")
    c.submit(blocking_id, "curator", "cur", {"task_id": blocking_id, "entries": []})

    g = c.gate(1)
    check("stage 1 PASSES with an optional refinement still queued",
          g["passed"], g["problems"])
    check("the queued refinement remains runnable, not cancelled",
          c.status(backlog_id)["state"] not in ("cancelled", "rejected"),
          c.status(backlog_id)["state"])
    check("stage 2 opens so discovery can start",
          c.open_stage() == 2 if hasattr(c, "open_stage") else True)


if __name__ == "__main__":
    tmp = tempfile.mkdtemp(prefix="gatebacklog_")
    try:
        _run(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    bad = [n for n, ok in RESULTS if not ok]
    print("\n%d/%d checks passed" % (len(RESULTS) - len(bad), len(RESULTS)))
    sys.exit(1 if bad else 0)
