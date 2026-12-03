#!/usr/bin/env python
"""Apply the pre-declared decision rule to the commissioned evidence.

Separate from `discriminating_tests.py` on purpose. The worker computed raw values; this step
turns them into a resolution using only the rule that was fixed in `commission.json` BEFORE the
values existed, and it refuses to run if the commission has been edited since.

Resolutions:
    DEFINITION_REJECTED   the partition is group-structured; refit with donor-aware correction
    DISCRETE_SUPPORTED    two subsets, recoverable and separable beyond the defining genes
    CONTINUUM_SUPPORTED   one population along a gradient
    PRESERVE_UNCERTAINTY  both explanations survive; the annotation must carry both

Usage:
    python supervisor_resolve.py --commission COMMISSION.json --tests discriminating_tests.json \
                                 --out resolution.json
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import exchange_common as ec

T0_AMI_LIMIT = 0.10
T1_DONOR_RECOVERY = 0.70
T2_AUROC = 0.70
T3_ALPHA = 0.05
T5_ARI = 0.60
T5_BOUNDARY_IQR = 0.25


def _num(d, k):
    v = d.get(k)
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def evaluate(tests):
    """Compute each test's verdict from raw values. Missing value -> NOT_ASSESSED (never a pass)."""
    out = {}

    t = tests.get("T0_group_structure", {})
    ami_c, ami_p = _num(t, "ami_partition_vs_cancer_type"), _num(t, "ami_partition_vs_published_label")
    out["T0_group_structure"] = {
        "values": {"ami_cancer_type": ami_c, "ami_published_label": ami_p,
                   "ami_donor": _num(t, "ami_partition_vs_donor")},
        "verdict": "NOT_ASSESSED" if ami_c is None else
                   ("FAIL" if (ami_c > T0_AMI_LIMIT and (ami_p is None or ami_c >= ami_p)) else "PASS"),
        "rule": "FAIL if AMI(partition, tumour type) > %.2f and >= AMI(partition, published label)" % T0_AMI_LIMIT}

    t = tests.get("T1_holdout_transfer", {})
    mo, p5 = _num(t, "margin_occupancy_heldout"), _num(t, "one_continuum_null_margin_occupancy_p5")
    rec = _num(t, "fraction_heldout_donors_with_both_subsets")
    out["T1_holdout_transfer"] = {
        "values": {"margin_occupancy_heldout": mo, "one_continuum_null_p5": p5,
                   "fraction_heldout_donors_with_both_subsets": rec,
                   "ari_transferred_vs_denovo": _num(t, "ari_transferred_vs_denovo_kmeans_in_heldout")},
        "verdict": "NOT_ASSESSED" if None in (mo, p5, rec) else
                   ("PASS" if (mo < p5 and rec >= T1_DONOR_RECOVERY) else "FAIL"),
        "rule": "PASS if margin occupancy < the one-continuum null's 5th percentile AND both "
                "subsets are present in >= %d%% of held-out donors" % (100 * T1_DONOR_RECOVERY),
        "not_assessable": t.get("cross_study_recovery")}

    t = tests.get("T2_evidence_beyond_defining_genes", {})
    aucs = {k: _num(t, k) for k in ("auroc_subset_vs_terminal", "auroc_subset0_vs_effectors",
                                    "auroc_subset1_vs_effectors")}
    out["T2_evidence_beyond_defining_genes"] = {
        "values": dict(aucs, n_defining_genes_dropped=_num(t, "n_defining_genes_dropped"),
                       top_defining_genes=t.get("top_defining_genes")),
        "verdict": "NOT_ASSESSED" if any(v is None for v in aucs.values()) else
                   ("PASS" if all(v >= T2_AUROC for v in aucs.values()) else "FAIL"),
        "rule": "PASS if all three AUROC >= %.2f after dropping the genes that define the axis" % T2_AUROC}

    t = tests.get("T3_holdout_unimodality", {})
    p = _num(t, "p_value")
    out["T3_holdout_unimodality"] = {
        "values": {"p_value": p, "in_sample_p_value": _num(t, "in_sample_p_value_for_contrast"),
                   "bimodality_coefficient_heldout": _num(t, "bimodality_coefficient_heldout")},
        "verdict": "NOT_ASSESSED" if p is None else ("PASS" if p < T3_ALPHA else "FAIL"),
        "rule": "PASS if Silverman p < %.2f on held-out donors (H0 = unimodal)" % T3_ALPHA}

    t = tests.get("T4_silhouette_vs_one_population_null", {})
    obs, n95 = _num(t, "observed_silhouette_worker_labels"), _num(t, "null_silhouette_p95")
    out["T4_silhouette_vs_one_population_null"] = {
        "values": {"observed": obs, "null_p95": n95,
                   "observed_kmeans_k2": _num(t, "observed_silhouette_kmeans_k2")},
        "verdict": "NOT_ASSESSED" if None in (obs, n95) else ("PASS" if obs > n95 else "FAIL"),
        "rule": "PASS if the observed silhouette exceeds the 95th percentile of the "
                "one-population null"}

    t = tests.get("T5_donor_bootstrap", {})
    ari, iqr = _num(t, "median_ari_vs_original"), _num(t, "boundary_iqr_as_fraction_of_axis_range")
    out["T5_donor_bootstrap"] = {
        "values": {"median_ari": ari, "boundary_iqr_fraction": iqr,
                   "ari_p25": _num(t, "ari_p25"), "ari_p75": _num(t, "ari_p75")},
        "verdict": "NOT_ASSESSED" if None in (ari, iqr) else
                   ("PASS" if (ari > T5_ARI and iqr < T5_BOUNDARY_IQR) else "FAIL"),
        "rule": "PASS if median ARI across donor bootstraps > %.2f AND boundary IQR < %d%% of the "
                "axis range" % (T5_ARI, 100 * T5_BOUNDARY_IQR)}
    return out


def resolve(ev):
    v = {k: ev[k]["verdict"] for k in ev}
    q3 = sum(v[k] == "PASS" for k in ("T3_holdout_unimodality", "T4_silhouette_vs_one_population_null",
                                      "T5_donor_bootstrap"))
    if v["T0_group_structure"] == "FAIL":
        return "DEFINITION_REJECTED", [
            "Refit the annotation with donor-aware correction before answering any of the three "
            "questions: as submitted, the partition carries more information about tumour type "
            "(AMI %s) than about any state label available here (AMI %s)."
            % (ev["T0_group_structure"]["values"]["ami_cancer_type"],
               ev["T0_group_structure"]["values"]["ami_published_label"]),
            "Rerun the same five tests on the refitted annotation; the rule does not change."]
    if v["T1_holdout_transfer"] == "PASS" and v["T2_evidence_beyond_defining_genes"] == "PASS" and q3 >= 2:
        return "DISCRETE_SUPPORTED", [
            "Report the two subsets with a marker-level definition for each (Masopust Box 2) and "
            "state the held-out recovery and the gene-dropout AUROCs next to them."]
    if q3 == 0 and v["T1_holdout_transfer"] == "FAIL":
        return "CONTINUUM_SUPPORTED", [
            "Replace the discrete labels with the graded score as the primary annotation; keep a "
            "declared operational threshold only if downstream work needs one, flagged arbitrary."]
    if v["T2_evidence_beyond_defining_genes"] != "PASS":
        # The commission reserves PRESERVE_UNCERTAINTY for combinations in which T2 passes. With
        # T2 failing there is no annotation to preserve: the candidate cannot be told apart from
        # cytotoxic effectors or from terminal cells once its own defining genes are removed.
        return "EVIDENCE_INSUFFICIENT", [
            "Drop the subset. T2 is %s: with the genes that define the axis removed, the candidate "
            "is not separable from conventional cytotoxic effectors and terminally exhausted cells, "
            "so neither a discrete label nor a graded score is supported."
            % ev["T2_evidence_beyond_defining_genes"]["verdict"].lower(),
            "If the subset is worth pursuing, it needs a definition that does not rest on the genes "
            "it was found with; that is a new task, not a revision."]
    return "PRESERVE_UNCERTAINTY", [
        "Both explanations survive the evidence. The revised annotation must carry BOTH: the graded "
        "score as the primary column, and an explicit unresolved band for the cells the evidence "
        "cannot place, rather than a hard call for every cell.",
        "Cap the confidence of any downstream claim that rests on the discrete labels at low."]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--commission", required=True)
    ap.add_argument("--tests", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--previous-resolution", default=None,
                    help="the resolution of the previous round; campaign.toml allows "
                         "max_revisions = 2, so a second identical rejection is final")
    a = ap.parse_args()

    with open(a.commission) as fh:
        c = json.load(fh)
    stated = c.pop("commission_sha256", None)
    if ec.sha256_text(json.dumps(c, sort_keys=True)) != stated:
        raise SystemExit("commission.json changed after it was issued; the decision rule is void")
    with open(a.tests) as fh:
        tests = json.load(fh)
    if not tests.get("commission", {}).get("hash_check", {}).get("matches"):
        raise SystemExit("the evidence was produced against a different commission")

    ev = evaluate(tests)
    resolution, required = resolve(ev)
    prev = None
    if a.previous_resolution:
        with open(a.previous_resolution) as fh:
            prev = json.load(fh).get("resolution")
        if prev == "DEFINITION_REJECTED" and resolution == "DEFINITION_REJECTED":
            resolution = "DEFINITION_REJECTED_FINAL"
            required = [
                "The revision budget is spent (campaign.toml max_revisions = 2) and the partition "
                "still fails the group-structure test. Withdraw the discrete labels as a finding.",
                "Produce the final annotation with the graded score as the primary column and an "
                "explicit unresolved band, so the uncertainty is carried forward rather than "
                "resolved by fiat.",
                "Any downstream task that needs a two-way call must use forced_binary_call and "
                "declare that it is an operational threshold, not a state boundary."]
    out = {"parent_task_id": c.get("parent_task_id"), "followup_task_id": c.get("followup_task_id"),
           "commission_sha256": stated, "evidence_file": os.path.basename(a.tests),
           "per_test": ev, "resolution": resolution, "required_changes": required,
           "previous_resolution": prev,
           "three_questions": c.get("three_questions"),
           "answers": {
               "Q1_recover_in_untouched_groups_without_changing_the_definition":
                   ev["T1_holdout_transfer"]["verdict"],
               "Q2_distinguishable_from_effectors_and_terminal_beyond_defining_genes":
                   ev["T2_evidence_beyond_defining_genes"]["verdict"],
               "Q3_discrete_better_than_continuous":
                   "%d of 3 discreteness tests passed (T3 %s, T4 %s, T5 %s)" % (
                       sum(ev[k]["verdict"] == "PASS" for k in
                           ("T3_holdout_unimodality", "T4_silhouette_vs_one_population_null",
                            "T5_donor_bootstrap")),
                       ev["T3_holdout_unimodality"]["verdict"],
                       ev["T4_silhouette_vs_one_population_null"]["verdict"],
                       ev["T5_donor_bootstrap"]["verdict"])}}
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({"resolution": resolution,
                      "verdicts": {k: ev[k]["verdict"] for k in ev},
                      "required_changes": required}, indent=2))


if __name__ == "__main__":
    main()
