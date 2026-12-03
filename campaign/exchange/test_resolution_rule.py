#!/usr/bin/env python
"""Every resolution the commission documents must have a code path, and vice versa.

The bug this exists to prevent: `resolve()` ended with an unconditional
`return "PRESERVE_UNCERTAINTY"`, while the commission reserved that outcome for combinations in
which T2 passes. A submission that failed T2 would have been told to preserve an annotation the
evidence could not support. It was invisible in the exercised run because T0 failed first.

Usage: python test_resolution_rule.py
Exit code 0 if every branch resolves as the commission says it should.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import supervisor_compare as sc  # noqa: E402
import supervisor_resolve as sr  # noqa: E402

TESTS = ["T0_group_structure", "T1_holdout_transfer", "T2_evidence_beyond_defining_genes",
         "T3_holdout_unimodality", "T4_silhouette_vs_one_population_null", "T5_donor_bootstrap"]


def ev(**verdicts):
    d = {t: {"verdict": verdicts[t], "values": {}} for t in TESTS}
    d["T0_group_structure"]["values"] = {"ami_cancer_type": 0.2, "ami_published_label": 0.03,
                                         "ami_donor": 0.2}
    return d


P, F, N = "PASS", "FAIL", "NOT_ASSESSED"
CASES = [
    ("T0 fails: group-structured", ev(T0_group_structure=F, T1_holdout_transfer=P,
                                      T2_evidence_beyond_defining_genes=P, T3_holdout_unimodality=P,
                                      T4_silhouette_vs_one_population_null=P, T5_donor_bootstrap=P),
     "DEFINITION_REJECTED"),
    ("Q1 and Q2 pass, 2 of 3 discreteness tests", ev(T0_group_structure=P, T1_holdout_transfer=P,
                                                     T2_evidence_beyond_defining_genes=P,
                                                     T3_holdout_unimodality=P,
                                                     T4_silhouette_vs_one_population_null=P,
                                                     T5_donor_bootstrap=F),
     "DISCRETE_SUPPORTED"),
    ("no discreteness at all and Q1 fails", ev(T0_group_structure=P, T1_holdout_transfer=F,
                                               T2_evidence_beyond_defining_genes=P,
                                               T3_holdout_unimodality=F,
                                               T4_silhouette_vs_one_population_null=F,
                                               T5_donor_bootstrap=F),
     "CONTINUUM_SUPPORTED"),
    ("mixed evidence, T2 passes", ev(T0_group_structure=P, T1_holdout_transfer=F,
                                     T2_evidence_beyond_defining_genes=P, T3_holdout_unimodality=F,
                                     T4_silhouette_vs_one_population_null=P, T5_donor_bootstrap=F),
     "PRESERVE_UNCERTAINTY"),
    ("mixed evidence, T2 fails", ev(T0_group_structure=P, T1_holdout_transfer=F,
                                    T2_evidence_beyond_defining_genes=F, T3_holdout_unimodality=F,
                                    T4_silhouette_vs_one_population_null=P, T5_donor_bootstrap=F),
     "EVIDENCE_INSUFFICIENT"),
    ("T2 not assessed is never a pass", ev(T0_group_structure=P, T1_holdout_transfer=F,
                                           T2_evidence_beyond_defining_genes=N,
                                           T3_holdout_unimodality=F,
                                           T4_silhouette_vs_one_population_null=P,
                                           T5_donor_bootstrap=F),
     "EVIDENCE_INSUFFICIENT"),
    ("Q1 passes but T2 fails: not discrete", ev(T0_group_structure=P, T1_holdout_transfer=P,
                                                T2_evidence_beyond_defining_genes=F,
                                                T3_holdout_unimodality=P,
                                                T4_silhouette_vs_one_population_null=P,
                                                T5_donor_bootstrap=P),
     "EVIDENCE_INSUFFICIENT"),
]


def main():
    bad = 0
    reached = set()
    for name, e, want in CASES:
        got, required = sr.resolve(e)
        reached.add(got)
        ok = got == want and bool(required)
        bad += not ok
        print("%-4s %-42s -> %s%s" % ("ok" if ok else "FAIL", name, got,
                                      "" if got == want else " (want %s)" % want))

    documented = set(sc.RULE["resolution"])
    missing = sorted(documented - reached)
    extra = sorted(reached - documented)
    print("%-4s %-42s documented %d, reached %d" % ("ok" if not (missing or extra) else "FAIL",
                                                    "commission rule and code agree",
                                                    len(documented), len(reached)))
    if missing:
        print("      documented but unreachable in these cases:", missing)
    if extra:
        print("      returned but not documented in commission.json:", extra)
    bad += bool(missing or extra)
    print("\n%d/%d checks passed" % (len(CASES) + 1 - bad, len(CASES) + 1))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
