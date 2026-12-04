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



def case_interrupt_between_publish_and_status(tmp):
    """A legitimate acceptance, interrupted mid-curation, then resumed.

    `_after_curator` publishes to the knowledge base before `submit` writes status.json. A process
    that dies in that window leaves the task `in_curation` with its entries already published; the
    curator resumes and retries the submission it believes did not complete. Measured before the
    guard: kb=2 for ONE finding, afterwards indistinguishable from two independent findings and
    read as corroboration by every later agent.
    """
    c = _fresh(tmp, "interrupt")
    c.submit("t1", "supervisor", "s1", _sv("t1", "ACCEPT"))
    c.claim_next("curator", "cur")
    entries = [{"claim": "X reproduces", "evidence": "t.csv", "status": "established",
                "limitations": "none"}]
    c._kb_add(entries, "t1", "", revision=c.status("t1")["revision"])   # the pre-crash publish
    check("5 interrupted curation published once", len(c.knowledge()) == 1, len(c.knowledge()))
    res = c.submit("t1", "curator", "cur", {"task_id": "t1", "entries": entries})   # resume
    check("5 resume completes the task", res["state"] == "accepted", res)
    check("5 the finding enters the knowledge base EXACTLY ONCE",
          len(c.knowledge()) == 1, "kb=%d" % len(c.knowledge()))
    e = c.knowledge()[0]
    check("5 the accepted attempt stays identifiable",
          e.get("revision") == 0 and bool(e.get("entry_id")),
          "revision=%s entry_id=%s" % (e.get("revision"), e.get("entry_id")))


def case_later_attempt_cannot_overwrite(tmp):
    """A corrected claim supersedes; it does not overwrite, and the old one stays traceable."""
    c = _fresh(tmp, "supersede")
    c.submit("t1", "supervisor", "s1", _sv("t1", "ACCEPT"))
    c.claim_next("curator", "cur")
    c.submit("t1", "curator", "cur", {"task_id": "t1", "entries": [
        {"claim": "X reproduces", "evidence": "t.csv", "status": "established",
         "limitations": "none"}]})
    first = c.knowledge()[0]["entry_id"]
    c._kb_add([{"claim": "X reproduces", "evidence": "t2.csv", "status": "established",
                "limitations": "corrected denominator"}], "t1", "", revision=1)
    kb = c.knowledge()
    check("6 a later attempt appends, it does not overwrite", len(kb) == 2, len(kb))
    old = [e for e in kb if e["entry_id"] == first][0]
    check("6 the earlier claim is marked superseded, not deleted",
          old.get("superseded_by") is not None, old.get("superseded_by"))
    check("6 the earlier claim keeps its source",
          old.get("evidence") == "t.csv" and old.get("revision") == 0, old)
    sup = c.superseded_claims()
    check("6 superseded_claims reports the correction and who consumed it",
          len(sup) == 1 and "consumed_by" in sup[0], sup)


def case_replay_of_the_same_attempt_is_suppressed(tmp):
    c = _fresh(tmp, "replay")
    e = [{"claim": "Y holds", "evidence": "t.csv", "status": "established", "limitations": "none"}]
    for _ in range(3):
        c._kb_add(e, "t1", "", revision=0)
    check("7 three replays of one attempt publish one entry",
          len(c.knowledge()) == 1, "kb=%d" % len(c.knowledge()))

if __name__ == "__main__":
    tmp = tempfile.mkdtemp(prefix="verdict_")
    try:
        case_clean_acceptance(tmp)
        case_clean_revision(tmp)
        case_malformed_verdict(tmp)
        case_acceptance_corrected_to_revision(tmp)
        case_interrupt_between_publish_and_status(tmp)
        case_later_attempt_cannot_overwrite(tmp)
        case_replay_of_the_same_attempt_is_suppressed(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    bad = [n for n, ok, _ in RESULTS if not ok]
    print("\n%d/%d checks passed" % (len(RESULTS) - len(bad), len(RESULTS)))
    sys.exit(1 if bad else 0)
