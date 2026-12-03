#!/usr/bin/env python
"""Self-check for the Box 2 gate in hooks.py (Masopust et al. 2026, Nat Rev Immunol 26:298-313, Box 2).

Run before the campaign starts, next to `python harness/selftest.py`:

    python campaign/check_box2_gate.py

Each case is a worker payload fragment plus the number of Box 2 problems it must produce. The point is
that the operator can see the gate fire, and see it stay quiet on ordinary prose, without starting a
campaign. Exits non-zero on the first mismatch.
"""
import os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hooks  # noqa: E402


def payload(summary="", analyst_supplied=(), findings=()):
    return {"task_id": "s3-02", "summary": summary, "commands_run": [], "scripts": [], "artifacts": [],
            "findings": list(findings), "verdict": {"name": "DISCOVERY", "evaluable": True,
            "outcome": "SUPPORTED", "value": None, "reason": ""}, "blocked": False, "blocked_reason": None,
            "followups": [], "analyst_supplied": list(analyst_supplied), "replication_structure": ""}


MARKER_DEF = {"what": "Definition of the Texglyco population: cells in the tex compartment with high "
                      "B3GNT2 and ST6GAL1 and low MGAT3",
              "why_not_staged": "the split is not in any published annotation",
              "verifiable_how": "re-cluster the tex cells and check the three markers"}
VAGUE_DEF = {"what": "Texglyco is the cluster with the highest glycosylation programme score",
             "why_not_staged": "new population", "verifiable_how": "re-cluster and inspect"}

CASES = [
    ("published names only",
     payload("Tpex cells separate from memory cells; the tex cluster and CD8.c14.Tex.TCF7 agree."), 0),
    ("ordinary prose with capital-T words",
     payload("The cells were split by study. This cluster is Terminal. Three states; total 12 clusters. "
             "Transcript counts per cell were thinned. Together these populations tracked the treatment."), 0),
    ("published names from every source vocabulary",
     payload("TEXterm and TRM cells, Tpex1 and Tpex2 clusters, CD8_Tn-CCR7 cells, the CD8.TPEX state, "
             "Lym T CD8+/GZMB+ cells and TEX-term cells all appear here."), 0),
    ("hyphenated -like form of a published name",
     payload("A Tpex-like population and a Tex-like cluster were recovered."), 0),
    ("ALL-CAPS invented name is caught, not mistaken for a gene symbol",
     payload("The TEXGLYCO population expands in these tumours."), 1),
    ("ALL-CAPS invented name with a digit",
     payload("We call this the TEXPROG2 subset of these cells."), 1),
    ("ALL-CAPS gene symbols in a population context stay unflagged",
     payload("GZMB+ and PDCD1+ cells dominate this population; TOX and ENTPD1 are higher."), 0),
    ("gene symbols are never population names",
     payload("TOX, TCF7, TIGIT and TNFRSF9 are higher in these cells; TCGA was not used."), 0),
    ("invented name, no definition -> 1 problem",
     payload("A Texglyco population separates inside tex."), 1),
    ("invented name defined with markers -> 0",
     payload("A Texglyco population separates inside tex.", [MARKER_DEF]), 0),
    ("invented name described without markers -> 1",
     payload("A Texglyco population separates inside tex.", [VAGUE_DEF]), 1),
    ("invented name in a finding, not the summary",
     payload("", findings=[{"claim": "Tdysglyco cells are enriched in liver metastases",
                            "evidence": "n = 7 donors", "evidence_command": "x", "confidence": "low"}]), 1),
    ("name outside a population context is not flagged",
     payload("Tophat2 was not used and Tximport was not run."), 0),
]


def main():
    bad = 0
    for name, p, want in CASES:
        got = hooks.box2_problems(p)
        ok = len(got) == want
        print("%-4s %-50s expected %d, got %d" % ("ok" if ok else "FAIL", name, want, len(got)))
        if not ok:
            bad += 1
            for g in got:
                print("       -", g[:160])
    vocab = hooks.published_vocabulary()
    want = {"naive", "memory", "effector", "trm", "tpex", "tex", "isg", "proliferating", "mait", "other",
            "texterm", "texprog", "temra", "extrm", "txp", "tscm",
            "cd8c14textcf7", "cd8tnccr7", "cd8tpex", "lymtcd8gzmb", "tpex1", "tmem"}
    missing = sorted(want - vocab)
    print("%-4s %-50s %d names, %d canonical keys present" % (
        "ok" if not missing else "FAIL", "campaign/state_vocabulary.csv loaded", len(vocab),
        len(want) - len(missing)))
    if missing:
        print("       missing keys:", missing)
    bad += bool(missing)
    print("%d/%d checks passed" % (len(CASES) + 1 - bad, len(CASES) + 1))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
