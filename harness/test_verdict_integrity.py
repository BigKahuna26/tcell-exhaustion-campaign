#!/usr/bin/env python
"""Does a supervisor's VERDICT -- and only the verdict -- control what reaches the knowledge base?

Written after another campaign reported a verdict parser that read "ACCEPT? No -- see below" and
an ACCEPT later corrected to REVISE as approvals; one affected task contributed 16 KB entries.

The four cases below are driven through the REAL submit path (claim -> submit -> state -> curate),
not against the parser in isolation, because the question is not "what does the parser return" but
"what reaches downstream workers".

Run: python harness/test_verdict_integrity.py
"""
import hashlib
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from harness.engine import Campaign, HarnessError  # noqa: E402

RESULTS = []


def check(name, cond, detail=""):
    RESULTS.append((name, bool(cond), detail))
    print("%-4s %s%s" % ("ok" if cond else "FAIL", name, "" if cond else "   -> %s" % (detail,)))


def _wres(tid, files_dir):
    open(os.path.join(files_dir, "s.py"), "w").write("print(1)\n")
    open(os.path.join(files_dir, "t.csv"), "w").write("a,b\n1,2\n")
    h = hashlib.sha256(open(os.path.join(files_dir, "t.csv"), "rb").read()).hexdigest()
    return {"task_id": tid, "summary": "did it", "commands_run": ["python s.py"],
            "scripts": ["s.py"],
            "artifacts": [{"path": "t.csv", "sha256": h, "description": "table"}],
            "findings": [{"claim": "x=1", "evidence": "t.csv",
                          "evidence_command": "python s.py", "confidence": "high"}],
            "verdict": {"name": "REPRODUCTION", "evaluable": True, "outcome": "SUPPORTED",
                        "value": "1", "reason": "r"},
            "blocked": False, "blocked_reason": None, "followups": [],
            "analyst_supplied": [], "replication_structure": "3 studies, 12 samples"}


def _sv(tid, decision="ACCEPT", changes=(), scope=None, why=""):
    p = {"task_id": tid, "decision": decision, "checked": ["numbers trace"],
         "commands_rerun": [{"command": "python s.py", "matched": True, "detail": "same"}],
         # A review may legitimately DISCUSS a rejected alternative. These strings exist so the
         # test proves that scanning rationale text for verdict keywords is not what decides.
         "unsupported_claims": [],
         "notes": [why] if why else ["considered ACCEPT, see below; also considered REVISE"],
         "required_changes": list(changes), "followups": [], "confidence": "high"}
    if decision == "REVISE":
        p["revision_scope"] = scope or "REANALYSIS"
    return p


def _fresh(tmp, name):
    """A campaign with one worker task already submitted and awaiting review."""
    root = os.path.join(tmp, name)
    c = Campaign(root, "verdict-test", "main")
    tasks = [{"id": "t1", "stage": 1, "kind": "analysis", "title": "T1",
              "text": "do the thing", "flags": {}}]
    c.init(tasks, [{"n": 1, "name": "S1", "gate": {"min_accepted": 1, "min_filed": 0}}],
           None, "brief", {})
    c.claim_next("worker", "w1")
    fdir = str(c.tdir("t1") / "files")      # claim_next returns ids; the packet carries files_dir
    os.makedirs(fdir, exist_ok=True)
    c.submit("t1", "worker", "w1", _wres("t1", fdir))
    c.claim_next("supervisor", "s1")
    return c


def _curate_if_possible(c):
    """Attempt the curation that publishes findings. Returns (reached_kb, note)."""
    try:
        c.claim_next("curator", "cur")
        res = c.submit("t1", "curator", "cur", {"task_id": "t1", "entries": [
            {"claim": "X reproduces", "evidence": "t.csv", "status": "established",
             "limitations": "none"}]})
        return len(c.knowledge()), res.get("state")
    except HarnessError as e:
        return len(c.knowledge()), "curation refused: %s" % str(e)[:60]


def case_clean_acceptance(tmp):
    c = _fresh(tmp, "accept")
    res = c.submit("t1", "supervisor", "s1", _sv("t1", "ACCEPT"))
    check("1 clean ACCEPT -> awaiting_curation", res["state"] == "awaiting_curation", res)
    n, state = _curate_if_possible(c)
    check("1 clean ACCEPT publishes the eligible finding", n == 1 and state == "accepted",
          "kb=%d state=%s" % (n, state))


def case_clean_revision(tmp):
    c = _fresh(tmp, "revise")
    res = c.submit("t1", "supervisor", "s1", _sv("t1", "REVISE", ["fix it"]))
    check("2 clean REVISE -> back to the worker", res["state"] == "queued", res)
    n, state = _curate_if_possible(c)
    check("2 clean REVISE publishes nothing", n == 0, "kb=%d state=%s" % (n, state))


def case_malformed_verdict(tmp):
    """The literal string from the other campaign's incident."""
    c = _fresh(tmp, "malformed")
    for bad in ["ACCEPT? No -- see below", "ACCEPT (but see below)", "accept", "ACCEPT\nREVISE", ""]:
        res = c.submit("t1", "supervisor", "s1", _sv("t1", bad))
        if res["ok"]:
            check("3 malformed verdict %r refused" % bad, False, "ACCEPTED IT")
            return
    check("3 malformed verdicts refused (5 spellings incl. 'ACCEPT? No -- see below')", True)
    st = c.status("t1")
    check("3 task stays in review after a malformed verdict",
          st["state"] == "in_review", st["state"])
    n, state = _curate_if_possible(c)
    check("3 malformed verdict publishes nothing", n == 0, "kb=%d state=%s" % (n, state))
    # the worker's artifacts must survive for the clarified resubmission
    check("3 worker artifacts preserved for clarification",
          os.path.exists(os.path.join(str(c.tdir("t1")), "files", "t.csv")))
    ok = c.submit("t1", "supervisor", "s1", _sv("t1", "REVISE", ["clarify"]))
    check("3 supervisor can still submit a well-formed verdict afterwards",
          ok["ok"] and ok["state"] == "queued", ok)


def case_acceptance_corrected_to_revision(tmp):
    """The dangerous one: ACCEPT lands, then the supervisor explicitly corrects it to REVISE."""
    c = _fresh(tmp, "corrected")
    res = c.submit("t1", "supervisor", "s1", _sv("t1", "ACCEPT"))
    check("4 initial ACCEPT lands", res["state"] == "awaiting_curation", res)
    corr = c.retract_review("t1", "s1",
                            _sv("t1", "REVISE", ["I was wrong; the denominator is wrong"],
                                why="correcting my earlier ACCEPT"))
    check("4 the accepting supervisor can retract before curation", corr["ok"], corr)
    st = c.status("t1")
    check("4 retraction returns the task to the worker", st["state"] == "queued", st["state"])
    n, state = _curate_if_possible(c)
    check("4 an ACCEPT corrected to REVISE publishes nothing",
          n == 0, "kb=%d state=%s" % (n, state))
    check("4 worker artifacts survive the retraction",
          os.path.exists(os.path.join(str(c.tdir("t1")), "files", "t.csv")))
    check("4 the retraction is recorded, not silent",
          os.path.exists(os.path.join(str(c.tdir("t1")), "review.r0.retracted.json")))

    # Only the accepting supervisor, and only before curation.
    c2 = _fresh(tmp, "corrected2")
    c2.submit("t1", "supervisor", "s1", _sv("t1", "ACCEPT"))
    try:
        c2.retract_review("t1", "s9", _sv("t1", "REVISE", ["not mine to retract"]))
        check("4 a different agent cannot retract someone else's ACCEPT", False, "allowed it")
    except HarnessError:
        check("4 a different agent cannot retract someone else's ACCEPT", True)
    bad = c2.retract_review("t1", "s1", _sv("t1", "ACCEPT"))
    check("4 a retraction carrying ACCEPT is refused", not bad["ok"], bad)
    _curate_if_possible(c2)
    try:
        c2.retract_review("t1", "s1", _sv("t1", "REVISE", ["too late"]))
        check("4 retraction refused once the findings are published", False, "allowed it")
    except HarnessError as e:
        check("4 retraction refused once the findings are published",
              "re-review" in str(e), str(e)[:70])


if __name__ == "__main__":
    tmp = tempfile.mkdtemp(prefix="verdict_")
    try:
        case_clean_acceptance(tmp)
        case_clean_revision(tmp)
        case_malformed_verdict(tmp)
        case_acceptance_corrected_to_revision(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    bad = [n for n, ok, _ in RESULTS if not ok]
    print("\n%d/%d checks passed" % (len(RESULTS) - len(bad), len(RESULTS)))
    sys.exit(1 if bad else 0)
