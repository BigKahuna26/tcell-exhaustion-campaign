#!/usr/bin/env python3
"""Stage 3 scorer, Januszyk-internal (version J1.0).

Replaces the Chung-recovery composite as the ADVANCEMENT criterion. Campaign steering, Dec 2026:
Chung et al. is inspiration and a wiring check, not the ground truth; scoring a discovery by how
well it reproduces another paper's mouse TF list turns discovery into reproduction. What decides
whether a regulatory candidate advances is whether it holds up inside the Januszyk data:

    J1  cross-tumour-type reproducibility
    J2  cross-donor AND cross-study reproducibility
    J3  survival of excluding the genes that defined the subset
    J4  survival of the study-bias control (permutation of study labels)
    J5  stability when the annotation changes

A candidate advances only if all five hold. Every threshold is read from
`benchmarks/stage3_thresholds.csv`; a missing or unreadable thresholds file raises rather than
defaulting, because a gate that silently passes everything is worse than one that crashes loudly.

The scorer reads RAW per-group values. It never reads a verdict, a pass flag or a composite from
the submission; those are computed here.

Submission contract (all CSVs, in the submission directory):

    regulator_calls.csv      candidate_id, regulator, subset, effect_size, pvalue
    reproducibility.csv      candidate_id, group_type, group, n_cells, n_called, n_total
                             group_type in {tumour_type, donor, study}; one row per group
    defining_gene_dropout.csv
                             candidate_id, effect_size_full, effect_size_without_defining_genes,
                             n_defining_genes_removed
    study_bias_control.csv   candidate_id, effect_size_observed, null_mean, null_p95,
                             n_permutations
    annotation_stability.csv candidate_id, annotation_variant, called, effect_size
    hypotheses.csv           candidate_id, regulator, partner_or_pathway, subset, direction,
                             predicted_molecular_readout, predicted_cell_state_readout, assay,
                             falsifier

Usage:
    python score3_januszyk.py SUBMISSION_DIR [--thresholds stage3_thresholds.csv] [--out score3j.json]
"""
import argparse
import csv
import hashlib
import json
import os
import sys

SCORER_VERSION = "J1.0"

GROUP_TYPES = ("tumour_type", "donor", "study")
DIRECTIONS = ("KO", "OE", "")   # "" is VALID and expected: card s3-07 rule 2 requires the
                                # direction be left empty where the evidence supports none, and
                                # an unjustified direction is worse than no direction. Rejecting
                                # "" made the card's own instruction unsubmittable.
# Trenton's two in vitro systems. Perturb-seq framing from Chung is deliberately absent: the
# hypotheses have to be testable in the assays this lab runs.
ASSAYS = ("NALM6_repeated_antigen", "BxPC3_organoid")

REQUIRED_FILES = {
    "regulator_calls.csv": ["candidate_id", "regulator", "subset", "effect_size", "pvalue"],
    "reproducibility.csv": ["candidate_id", "group_type", "group", "n_cells", "n_called", "n_total"],
    "defining_gene_dropout.csv": ["candidate_id", "effect_size_full",
                                  "effect_size_without_defining_genes", "n_defining_genes_removed"],
    "study_bias_control.csv": ["candidate_id", "effect_size_observed", "null_mean", "null_p95",
                               "n_permutations"],
    "annotation_stability.csv": ["candidate_id", "annotation_variant", "called", "effect_size"],
    "hypotheses.csv": ["candidate_id", "regulator", "partner_or_pathway", "subset",
                       "direction", "predicted_molecular_readout",
                       "predicted_cell_state_readout", "assay", "falsifier",
                       "population_confidence", "mechanism_confidence"],
}
NUMERIC = {
    "regulator_calls.csv": ["effect_size", "pvalue"],
    "reproducibility.csv": ["n_cells", "n_called", "n_total"],
    "defining_gene_dropout.csv": ["effect_size_full", "effect_size_without_defining_genes",
                                  "n_defining_genes_removed"],
    "study_bias_control.csv": ["effect_size_observed", "null_mean", "null_p95", "n_permutations"],
    "annotation_stability.csv": ["effect_size"],
    "hypotheses.csv": [],
}


class ScoringError(Exception):
    """Raised when the submission cannot be scored at all. Callers must fail closed."""


# --- NOT APPLICABLE support -------------------------------------------------
# A criterion that CANNOT BE FORMED on a chosen comparison is NOT APPLICABLE. It
# is excluded from the advancement decision rather than scored zero, because a
# zero is indistinguishable from a failed test. This is the distinction the
# brief's acceptance test turns on:
#   NOT APPLICABLE  -> the comparison legitimately has no such contrast; skip it.
#   MISSING         -> a required criterion has no evidence; FAIL, never skip.
# The two must never collapse into each other.
NA = "NOT_APPLICABLE"

# Criteria that may legitimately be NA, with the condition that makes them so.
NA_ELIGIBLE = {
    "chung_calibration": "no TEXterm-like and TRM-like pair in the chosen comparison",
}
# Criteria that may NEVER be NA: absent evidence is a failure, not an exemption.
# These are the keys this scorer actually emits. They were previously spelled
# "cross_study_recurrence", "separation_from_alternatives", "no_single_driver",
# "study_bias_independence", "annotation_stability" -- names that appear nowhere else in the
# codebase, so resolve_na() matched nothing and the whole NOT APPLICABLE mechanism the
# preregistration describes at length was dead code on the advancement path.
NA_FORBIDDEN = ("J1_cross_tumour_type", "J2_cross_donor_and_study", "J3_defining_gene_dropout",
                "J4_study_bias_control", "J5_annotation_stability")


def resolve_na(crit):
    """Split a criterion dict into (counted, not_applicable, missing).

    `crit` maps criterion name -> value, where the value may be the string NA.
    Raises if a criterion in NA_FORBIDDEN is marked NA.
    """
    counted, na, missing = {}, {}, []
    for k, v in crit.items():
        if v == NA or (isinstance(v, dict) and v.get("status") == NA):
            if k in NA_FORBIDDEN:
                raise ValueError(
                    f"criterion {k!r} was marked NOT_APPLICABLE, but absent evidence for it is a "
                    f"FAILURE, not an exemption (brief Part 2, Stage 3). Supply the evidence or "
                    f"fail the candidate.")
            na[k] = NA_ELIGIBLE.get(k, "declared not applicable")
        elif v is None:
            missing.append(k)
        else:
            counted[k] = v
    return counted, na, missing


def _margin(observed, bar, higher_is_better=True):
    """Distance from a criterion's observed value to its frozen bar.

    Reported, never acted on: the bar does not move. `near` flags a decision that a plausible
    confound could flip, which is the difference between "this passed" and "this passed by enough
    that the sensitivity analyses cannot overturn it".
    """
    if observed is None or bar is None:
        return None
    obs, b = float(observed), float(bar)
    margin = obs - b if higher_is_better else b - obs
    scale = abs(b) if b else 1.0
    return {"observed": round(obs, 4), "threshold": round(b, 4),
            "margin": round(margin, 4),
            "margin_relative_to_threshold": round(margin / scale, 4),
            "near": bool(margin >= 0 and margin <= 0.25 * scale)}


def submission_provenance(submission_dir, tables):
    """What the gate actually read: every input file, its sha256, and the declared split.

    A verdict is only as traceable as its inputs. Recording the files and their hashes alongside
    the result means a later disagreement can be settled by re-reading the same bytes rather than
    by re-running and hoping the inputs were the same.
    """
    prov = {"submission_dir": os.path.abspath(submission_dir), "files": {}}
    for name in sorted(REQUIRED_FILES):
        fp = os.path.join(submission_dir, name)
        if os.path.exists(fp):
            with open(fp, "rb") as fh:
                prov["files"][name] = {"sha256": hashlib.sha256(fh.read()).hexdigest(),
                                       "bytes": os.path.getsize(fp),
                                       "n_rows": len(tables.get(name, []))}
        else:
            prov["files"][name] = {"sha256": None, "bytes": None, "n_rows": None}
    splits = sorted({str(r.get("split") or "").strip()
                     for rows in tables.values() for r in rows
                     if str(r.get("split") or "").strip()})
    prov["split_declared_in_submission"] = splits or None
    prov["split_note"] = (
        "Stage 3 develops on split == 'development' only; the split is attached by joining "
        "januszyk_split_v1.csv on (study, cancer), never on study alone. If no split column is "
        "declared here, the scorer cannot confirm which split the submission used - it is the "
        "submission's responsibility to state it.")
    return prov

def load_thresholds(path):
    """Thresholds from a staged file. Raises if missing, empty, or non-numeric."""
    if not os.path.exists(path):
        raise ScoringError("thresholds file %s is missing; the gate cannot invent a bar" % path)
    out = {}
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ScoringError("thresholds file %s is empty" % path)
    for r in rows:
        name = (r.get("name") or "").strip()
        if not name:
            raise ScoringError("thresholds file %s has a row with no name" % path)
        try:
            out[name] = float(r["value"])
        except (TypeError, ValueError, KeyError):
            raise ScoringError("threshold %r has a non-numeric value %r" % (name, r.get("value")))
    for need in ("min_group_fraction", "min_tumour_types", "min_donors", "min_studies",
                 "defining_gene_retain_fraction", "min_permutations", "min_annotation_variants",
                 "min_advancing_candidates"):
        if need not in out:
            raise ScoringError("thresholds file %s is missing %r" % (path, need))
    return out


def read_table(d, name):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        raise ScoringError("%s is missing" % name)
    with open(p, newline="") as fh:
        rows = list(csv.DictReader(fh))
        cols = (csv.DictReader(open(p, newline="")).fieldnames) or []
    miss = [c for c in REQUIRED_FILES[name] if c not in cols]
    if miss:
        raise ScoringError("%s is missing columns %s" % (name, miss))
    if not rows:
        raise ScoringError("%s has a header but no rows" % name)
    for i, r in enumerate(rows, start=2):
        for c in NUMERIC[name]:
            v = r.get(c)
            if v is None or str(v).strip() == "":
                raise ScoringError("%s line %d: %s is empty" % (name, i, c))
            try:
                float(v)
            except ValueError:
                raise ScoringError("%s line %d: %s is not numeric (%r)" % (name, i, c, v))
    return rows


def _f(r, c):
    return float(r[c])


def score(submission_dir, thresholds_path):
    """Compute each candidate's five criteria and the advancement decision. Never reads a verdict."""
    th = load_thresholds(thresholds_path)
    tables = {n: read_table(submission_dir, n) for n in REQUIRED_FILES}

    calls = tables["regulator_calls.csv"]
    candidates = [r["candidate_id"] for r in calls]
    if len(set(candidates)) != len(candidates):
        raise ScoringError("regulator_calls.csv has duplicate candidate_id values")
    known = set(candidates)
    for name in ("reproducibility.csv", "defining_gene_dropout.csv", "study_bias_control.csv",
                 "annotation_stability.csv", "hypotheses.csv"):
        orphan = sorted({r["candidate_id"] for r in tables[name]} - known)
        if orphan:
            raise ScoringError("%s has candidate_id values absent from regulator_calls.csv: %s"
                               % (name, orphan[:5]))
    bad_gt = sorted({r["group_type"] for r in tables["reproducibility.csv"]} - set(GROUP_TYPES))
    if bad_gt:
        raise ScoringError("reproducibility.csv has group_type outside %s: %s" % (list(GROUP_TYPES), bad_gt))
    for r in tables["reproducibility.csv"]:
        if _f(r, "n_total") <= 0:
            raise ScoringError("reproducibility.csv: n_total must be > 0 (candidate %s, group %s)"
                               % (r["candidate_id"], r["group"]))
        if _f(r, "n_called") > _f(r, "n_total"):
            raise ScoringError("reproducibility.csv: n_called > n_total (candidate %s, group %s)"
                               % (r["candidate_id"], r["group"]))
    bad_dir = sorted({str(r["direction"]).strip() for r in tables["hypotheses.csv"]}
                     - set(DIRECTIONS))
    if bad_dir:
        raise ScoringError(
            "hypotheses.csv has direction outside %s: %s. An empty direction is allowed and is the "
            "correct entry where the evidence supports no perturbation direction."
            % ([d for d in DIRECTIONS if d], bad_dir))
    bad_assay = sorted({r["assay"] for r in tables["hypotheses.csv"]} - set(ASSAYS))
    if bad_assay:
        raise ScoringError("hypotheses.csv has assay outside %s: %s" % (list(ASSAYS), bad_assay))
    for r in tables["hypotheses.csv"]:
        # s3-07 rule 4: the two confidences are separate values and must not be collapsed.
        # They were not validated at all, so both could be blank and still pass.
        for c in ("population_confidence", "mechanism_confidence"):
            if not str(r.get(c) or "").strip():
                raise ScoringError(
                    "hypotheses.csv: %s is empty for candidate %s. Population confidence and "
                    "mechanism confidence are separate judgements and both are required -- a "
                    "well-replicated population carrying a speculative partner is the expected "
                    "case, not a missing value." % (c, r["candidate_id"]))
        for c in ("falsifier", "predicted_molecular_readout", "predicted_cell_state_readout",
                  "partner_or_pathway"):
            if not str(r.get(c) or "").strip():
                raise ScoringError("hypotheses.csv: %s is empty for candidate %s"
                                   % (c, r["candidate_id"]))

    per = {}
    for cid in candidates:
        rep = [r for r in tables["reproducibility.csv"] if r["candidate_id"] == cid]
        crit = {}

        def group_stat(gt, min_groups):
            """Reproducibility across UNIQUE groups of one type.

            Counts distinct group identifiers, not rows. Counting rows lets the same patient
            contribute twice -- a donor who appears in two studies, or two labels/contrasts drawn
            from one cohort -- and inflates apparent independent replication. Measured on the
            fixtures: five rows carrying donor ids P1, P1, P2, P3, P4 is four patients, and
            row-counting passed the five-donor bar on it.
            """
            rows = [r for r in rep if r["group_type"] == gt]
            seen = {}
            for r in rows:
                g = str(r["group"]).strip()
                if g in seen:
                    raise ScoringError(
                        "reproducibility.csv: candidate %s has %s group %r more than once. Each "
                        "group is one independent unit and must appear once; if the same donor or "
                        "study contributed through several contrasts, aggregate them into one row "
                        "before scoring, because two rows for one patient are not two replicates."
                        % (cid, gt, g))
                seen[g] = r
            n = len(seen)
            frac = (sum(1 for r in seen.values()
                        if _f(r, "n_called") / _f(r, "n_total") > 0.5) / n) if n else 0.0
            return {"n_unique_groups": n, "n_rows": len(rows),
                    "fraction_of_groups_reproducing": round(frac, 4),
                    "min_groups_required": min_groups,
                    "margin_n_groups": _margin(n, min_groups),
                    "margin_fraction": _margin(frac, th["min_group_fraction"]),
                    "pass": bool(n >= min_groups and frac >= th["min_group_fraction"])}

        crit["J1_cross_tumour_type"] = group_stat("tumour_type", int(th["min_tumour_types"]))
        donor = group_stat("donor", int(th["min_donors"]))
        study = group_stat("study", int(th["min_studies"]))
        crit["J2_cross_donor_and_study"] = {"donor": donor, "study": study,
                                            "pass": bool(donor["pass"] and study["pass"])}

        dg = [r for r in tables["defining_gene_dropout.csv"] if r["candidate_id"] == cid]
        if not dg:
            crit["J3_defining_gene_dropout"] = {"pass": False, "reason": "no row for this candidate"}
        else:
            full, wo = _f(dg[0], "effect_size_full"), _f(dg[0], "effect_size_without_defining_genes")
            keeps = abs(wo) >= th["defining_gene_retain_fraction"] * abs(full)
            crit["J3_defining_gene_dropout"] = {
                "effect_size_full": full, "effect_size_without_defining_genes": wo,
                "retained_fraction": round(abs(wo) / abs(full), 4) if full else None,
                "same_sign": bool(full * wo > 0),
                "n_defining_genes_removed": _f(dg[0], "n_defining_genes_removed"),
                "margin_retained": _margin(abs(wo) / abs(full) if full else None,
                                           th["defining_gene_retain_fraction"]),
                "uninformative_if_per_gene": bool(full and abs(abs(wo) / abs(full) - 1.0) < 0.05),
                "pass": bool(keeps and full * wo > 0)}

        sb = [r for r in tables["study_bias_control.csv"] if r["candidate_id"] == cid]
        if not sb:
            crit["J4_study_bias_control"] = {"pass": False, "reason": "no row for this candidate"}
        else:
            obs, p95, nperm = _f(sb[0], "effect_size_observed"), _f(sb[0], "null_p95"), _f(sb[0], "n_permutations")
            crit["J4_study_bias_control"] = {
                "effect_size_observed": obs, "null_p95": p95, "null_mean": _f(sb[0], "null_mean"),
                "n_permutations": nperm,
                "margin_over_null_p95": _margin(abs(obs), abs(p95)),
                "pass": bool(abs(obs) > abs(p95) and nperm >= th["min_permutations"])}

        st = [r for r in tables["annotation_stability.csv"] if r["candidate_id"] == cid]
        called = [r for r in st if str(r.get("called")).strip().lower() in ("1", "true", "yes")]
        crit["J5_annotation_stability"] = {
            "n_annotation_variants": len(st), "n_variants_calling_it": len(called),
            "variants": sorted({r["annotation_variant"] for r in st}),
            "margin_variants": _margin(len(called), th["min_annotation_variants"]),
            "pass": bool(len(called) >= th["min_annotation_variants"])}

        # --- Independent-evidence census (REPORTED, not a pass/fail gate) ---------------
        # Counts the units supporting the claim and marks the ones whose identifier the staged
        # data does not carry. An identifier that is UNAVAILABLE is reported as None, never as a
        # count: absence of a sample id is not evidence of one sample. `shared_patient_units`
        # names unit pairs the submission itself declared as drawn from the same patients -- those
        # are sensitivity checks, not independent replication, and the patients count once.
        census = {}
        for unit, gt in (("donors", "donor"), ("studies", "study"), ("cancer_types", "tumour_type"),
                         ("samples", "sample")):
            rows_u = [r for r in rep if r["group_type"] == gt]
            census[unit] = (len({str(r["group"]).strip() for r in rows_u}) if rows_u else None)
        census["cells"] = (sum(_f(r, "n_cells") for r in rep if r["group_type"] == "donor")
                           or None)
        shared = sorted({str(r.get("shares_patients_with") or "").strip()
                         for r in rep} - {""})
        crit_independence = {
            "counts": census,
            "identifiers_unavailable": sorted(k for k, v in census.items() if v is None),
            "shared_patient_units": shared,
            "note": ("units with an unavailable identifier are None, not 0 and not 1; "
                     "units listed in shared_patient_units are sensitivity checks on the same "
                     "patients and are not independent replication"),
        }

        # Enforce the NA rules on the advancement criteria. All five are NA_FORBIDDEN, so a
        # submission marking any of them NOT APPLICABLE raises here rather than silently
        # skipping a criterion. resolve_na() was previously never called.
        counted, not_applicable, missing = resolve_na(crit)
        if missing:
            raise ScoringError(
                "candidate %s has no value for %s; absent evidence fails a criterion, it does "
                "not skip it" % (cid, ", ".join(sorted(missing))))
        adv = all(counted[k]["pass"] for k in counted)
        per[cid] = {"regulator": [r for r in calls if r["candidate_id"] == cid][0]["regulator"],
                    "subset": [r for r in calls if r["candidate_id"] == cid][0]["subset"],
                    "criteria": crit, "evidence_independence": crit_independence,
                    "advances": bool(adv),
                    "has_hypothesis": any(r["candidate_id"] == cid for r in tables["hypotheses.csv"])}

    advancing = sorted(c for c, v in per.items() if v["advances"])
    missing_hyp = sorted(c for c in advancing if not per[c]["has_hypothesis"])
    passed = bool(len(advancing) >= th["min_advancing_candidates"] and not missing_hyp)
    return {"scorer": "score3_januszyk", "scorer_version": SCORER_VERSION,
            "thresholds": th, "thresholds_file": os.path.abspath(thresholds_path),
            "n_candidates": len(candidates), "n_advancing": len(advancing),
            "advancing_candidates": advancing,
            "advancing_without_a_testable_hypothesis": missing_hyp,
            "per_candidate": per, "passed": passed,
            # What the gate actually read. A verdict is only as traceable as its inputs.
            "provenance": submission_provenance(submission_dir, tables),
            "near_threshold": sorted(
                cid for cid, v in per.items()
                for crit in v["criteria"].values()
                for m in (crit.values() if isinstance(crit, dict) else [])
                if isinstance(m, dict) and m.get("near")),
            "decision_basis": "cross-tumour-type, cross-donor and cross-study reproducibility, "
                              "survival of dropping the defining genes, survival of the study-bias "
                              "control, and stability when the annotation changes"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("submission_dir")
    ap.add_argument("--thresholds", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                         "stage3_thresholds.csv"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    try:
        res = score(a.submission_dir, a.thresholds)
    except ScoringError as exc:
        print(json.dumps({"error": str(exc)}, indent=2))
        return 1
    txt = json.dumps(res, indent=2)
    if a.out:
        open(a.out, "w").write(txt)
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
