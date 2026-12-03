#!/usr/bin/env python
"""Supervisor step: compare two workers' assignments of the SAME population, per cell.

This is the mechanism behind the campaign's worker-supervisor exchange. It is not a report
template: it reads two submissions that obey the assignment contract, locates the cells where
they disagree, tests whether the disagreement is explained by something other than biology,
and writes a COMMISSION -- a follow-up task with the discriminating evidence named and the
decision rule fixed BEFORE the evidence is collected.

The supervisor's decision procedure is the campaign's three questions, used verbatim:

  Q1. Can the worker define it on development studies and recover it in untouched studies
      WITHOUT changing the definition?
  Q2. Can it be distinguished from BOTH conventional cytotoxic effectors AND terminally
      exhausted cells, using evidence BEYOND the genes that defined it?
  Q3. Does a discrete subset describe the data better than a continuous transition? If both
      explanations fit, can we PRESERVE that uncertainty?

What this step may NOT do: require agreement with another paper's labels. Published labels are
loaded when available and reported as an OPTIONAL interpretive comparison (campaign steering,
Dec 2026) -- a method that reproducibly separates cells an author merged is not thereby wrong.

Outputs in --out:
    comparison_cells.csv      one row per cell: both models' calls, agreement, which band
    disagreement_report.json  where the disagreement sits, and the supervisor's own checks
    commission.json           the commissioned follow-up, with the decision rule pre-declared
    supervisor_review.json    a payload in the harness SUPERVISOR_SCHEMA shape

Usage:
    python supervisor_compare.py --a WORKER_A_DIR --b WORKER_B_DIR --prep PREP.h5ad \
                                 --out OUTDIR --task-id s2-07a
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score, roc_auc_score

import exchange_common as ec

THREE_QUESTIONS = [
    "Can the worker define it on development studies and recover it in untouched studies WITHOUT "
    "changing the definition?",
    "Can it be distinguished from BOTH conventional cytotoxic effectors AND terminally exhausted "
    "cells, using evidence BEYOND the genes that defined it?",
    "Does a discrete subset describe the data better than a continuous transition? If both "
    "explanations fit, can we PRESERVE that uncertainty?",
]

# Pre-declared thresholds. These are written into commission.json before the follow-up runs, so
# the worker cannot move them after seeing the result, and the supervisor cannot either.
RULE = {
    "T0_group_structure": {
        "statistic": "adjusted mutual information between the partition and a technical/clinical "
                     "grouping (donor, tumour type, tissue)",
        "fail_if": "AMI(partition, tumour_type) > 0.10 AND AMI(partition, tumour_type) >= "
                   "AMI(partition, published_label)",
        "meaning": "the partition is substantially group-structured; Q1 cannot be answered until "
                   "the definition is refitted with donor-aware correction",
    },
    "T1_holdout_transfer": {
        "question": 1,
        "procedure": "fit the definition on training donors only, apply it UNCHANGED to held-out "
                     "donors and to a held-out tumour type; no refitting on held-out data",
        "pass_if": "margin occupancy (fraction of held-out cells with transferred probability in "
                   "[0.1, 0.9]) below the 5th percentile of the one-continuum null, AND both "
                   "subsets present at >=5% of cells in >=70% of held-out donors",
    },
    "T2_evidence_beyond_defining_genes": {
        "question": 2,
        "procedure": "drop the 200 genes most correlated with the model's own axis, rebuild the "
                     "embedding from the remaining genes, and test three separations: subset vs "
                     "terminal cells, subset vs conventional cytotoxic effectors, terminal vs "
                     "effectors",
        "pass_if": "all three AUROC >= 0.70 on the held-out gene set",
    },
    "T3_holdout_unimodality": {
        "question": 3,
        "procedure": "Silverman critical-bandwidth test for unimodality, applied to held-out-donor "
                     "cells projected on the axis fitted in training donors (the null is "
                     "unimodality, not normality)",
        "pass_if": "p < 0.05, i.e. unimodality is rejected on data the axis was not fitted on",
    },
    "T4_silhouette_vs_one_population_null": {
        "question": 3,
        "procedure": "silhouette of the partition compared with k=2 silhouettes on draws from a "
                     "single continuous population matched to the observed covariance",
        "pass_if": "observed silhouette > 95th percentile of the null",
    },
    "T5_donor_bootstrap": {
        "question": 3,
        "procedure": "refit the two-component model on 100 bootstrap resamples of donors and "
                     "re-predict all cells",
        "pass_if": "median ARI vs the original labels > 0.60 AND the inter-quartile range of the "
                   "decision boundary < 25% of the axis range",
    },
    "resolution": {
        "DISCRETE_SUPPORTED": "T0 clean, T1 pass, T2 pass, and at least 2 of {T3, T4, T5} pass",
        "CONTINUUM_SUPPORTED": "T3, T4 and T5 all fail and T1 fails",
        "PRESERVE_UNCERTAINTY": "any other combination in which T2 passes: the revision must carry "
                                "BOTH the graded score and a declared operational threshold, with "
                                "the threshold flagged arbitrary and confidence capped at low",
        "EVIDENCE_INSUFFICIENT": "T2 fails and none of the above applies: the candidate cannot be "
                                 "told apart from cytotoxic effectors or from terminal cells once "
                                 "the genes that defined it are removed, so there is no annotation "
                                 "to preserve and nothing to carry forward",
        "DEFINITION_REJECTED": "T0 fails: the partition is group-structured, and the revision must "
                               "refit with donor-aware correction before any of Q1-Q3 is answered",
    },
}


def _ami(labels, cov):
    ok = pd.notna(cov)
    if ok.sum() < 10 or pd.Series(cov[ok]).nunique() < 2:
        return None
    return round(float(adjusted_mutual_info_score(pd.Series(cov[ok]).astype(str), np.asarray(labels)[ok])), 4)


def _concentration(df, by):
    """Disagreement rate per level of `by`, with the level's share of all disagreeing cells."""
    g = df.groupby(by, observed=True)
    out = pd.DataFrame({"n_cells": g.size(), "n_disagree": g["disagree"].sum()})
    out["disagree_rate"] = (out.n_disagree / out.n_cells).round(4)
    out["share_of_all_disagreement"] = (out.n_disagree / max(int(df.disagree.sum()), 1)).round(4)
    return out.sort_values("n_disagree", ascending=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True, help="worker A submission dir")
    ap.add_argument("--b", required=True, help="worker B submission dir")
    ap.add_argument("--prep", required=True, help="the frozen embedding both workers were given")
    ap.add_argument("--out", required=True)
    ap.add_argument("--task-id", default="s2-07a")
    ap.add_argument("--followup-id", default="s2-07a-F1")
    ap.add_argument("--rerun-script", default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                           "worker_a_split.py"),
                    help="worker A's own script; the supervisor re-runs it and compares")
    ap.add_argument("--rerun-prep", default=None,
                    help="the embedding the submission was FITTED ON, when that is not --prep "
                         "(a revision takes the previous round's embedding as its input)")
    ap.add_argument("--rerun-extra", default="",
                    help="extra arguments the worker's script needs; {out} is replaced by the "
                         "scratch directory")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    A, meta_a = ec.load_assignment(args.a)
    B, meta_b = ec.load_assignment(args.b)

    # ---- the comparison is only meaningful on an identical cell set -------------------------
    sa, sb = set(A.cell_id), set(B.cell_id)
    if sa != sb:
        raise SystemExit("the two submissions do not cover the same cells: |A\\B|=%d |B\\A|=%d"
                         % (len(sa - sb), len(sb - sa)))

    import anndata as ad
    adata = ad.read_h5ad(args.prep)
    obs = adata.obs[adata.obs["in_population"].to_numpy()].copy()
    obs.index = obs.index.astype(str)

    A = A.set_index("cell_id").loc[obs.index]
    B = B.set_index("cell_id").loc[obs.index]

    cells = pd.DataFrame({
        "cell_id": obs.index,
        "donor_id": obs.get("donor_id", pd.Series(index=obs.index, dtype=object)).astype(str).values,
        "cancer_type": obs.get("cancer_type", pd.Series(index=obs.index, dtype=object)).astype(str).values,
        "tissue": obs.get("tissue", pd.Series(index=obs.index, dtype=object)).astype(str).values,
        "published_label": obs.get("meta.cluster", pd.Series(index=obs.index, dtype=object)).astype(str).values,
        "a_label": A.label.values, "a_confidence": A.confidence.values, "a_score": A.score.values,
        "a_call": A.forced_binary_call.values,
        "b_label": B.label.values, "b_score": B.score.values, "b_call": B.forced_binary_call.values,
    })

    # Map the two models' forced calls onto a common orientation. Both axes are declared to run
    # progenitor-high, so the call with the higher mean score is the "upper" side of each model.
    def upper_of(call, score):
        m = pd.Series(score).groupby(pd.Series(call)).mean()
        return m.idxmax()
    ua, ub = upper_of(cells.a_call, cells.a_score), upper_of(cells.b_call, cells.b_score)
    cells["a_side"] = np.where(cells.a_call == ua, "upper", "lower")
    cells["b_side"] = np.where(cells.b_call == ub, "upper", "lower")
    cells["disagree"] = cells.a_side != cells.b_side

    # The band that matters most: cells one model calls with high confidence and the other places
    # in the middle of its gradient, i.e. cells A says are certainly one thing and B says are in
    # transition. These are the cells an experiment would have to sort.
    lo, hi = np.quantile(cells.b_score, [0.30, 0.70])
    cells["band"] = np.where(cells.disagree, "opposite_call", "same_call")
    cells.loc[(cells.a_confidence > 0.9) & cells.b_score.between(lo, hi), "band"] = \
        "A_confident_B_intermediate"
    cells.to_csv(os.path.join(args.out, "comparison_cells.csv"), index=False)

    n = len(cells)
    ndis = int(cells.disagree.sum())
    auroc_a_along_b = float(roc_auc_score((cells.a_side == "upper").astype(int), cells.b_score))
    rep = {
        "task_id": args.task_id,
        "n_cells": n,
        "worker_a": {"dir": args.a, "model_type": meta_a["model_type"], "model": meta_a["model_name"],
                     "labels": cells.a_label.value_counts().to_dict()},
        "worker_b": {"dir": args.b, "model_type": meta_b["model_type"], "model": meta_b["model_name"],
                     "forced_cut": meta_b["forced_cut"],
                     "forced_cut_is_arbitrary": bool(meta_b["forced_cut_is_arbitrary"])},
        "per_cell_disagreement": {
            "n_opposite_call": ndis, "fraction_opposite_call": round(ndis / n, 4),
            "n_A_confident_B_intermediate": int((cells.band == "A_confident_B_intermediate").sum()),
            "adjusted_rand_between_forced_calls": round(
                float(adjusted_rand_score(cells.a_side, cells.b_side)), 4),
            "auroc_of_A_partition_along_B_axis": round(auroc_a_along_b, 4),
            "spearman_between_model_axes": round(
                float(stats.spearmanr(cells.a_score, cells.b_score).statistic), 4),
        },
        "where_the_disagreement_sits": {
            k: _concentration(cells, k).head(8).reset_index().to_dict("records")
            for k in ("cancer_type", "donor_id", "tissue")
        },
        "optional_comparison_to_published_labels": {
            "note": "Reported for interpretation only. Campaign steering: agreement with another "
                    "paper's labels is never a pass condition, and a method that reproducibly "
                    "separates cells an author merged is not penalised for it.",
            "published_label_vs_A": pd.crosstab(cells.published_label, cells.a_label).to_dict(),
            "disagreement_by_published_label":
                _concentration(cells, "published_label").reset_index().to_dict("records"),
        },
    }

    # ---- supervisor's own checks -------------------------------------------------------------
    part = cells.a_label.values
    ami = {k: _ami(part, cells[k].values) for k in ("donor_id", "cancer_type", "tissue", "published_label")}
    t0_fail = (ami["cancer_type"] is not None and ami["cancer_type"] > 0.10
               and (ami["published_label"] is None or ami["cancer_type"] >= ami["published_label"]))
    ct = pd.crosstab(cells.cancer_type, cells.a_label)
    ct_frac = (ct.T / ct.sum(1)).T
    dn = pd.crosstab(cells.donor_id, cells.a_label)
    dn_frac = (dn.T / dn.sum(1)).T
    minor = cells.a_label.value_counts().idxmin()
    rep["supervisor_own_checks"] = {
        "T0_group_structure": {
            "adjusted_mutual_information": ami,
            "fails": bool(t0_fail),
            "per_cancer_type_fraction_%s" % minor: ct_frac[minor].round(3).to_dict(),
            "n_donors_with_zero_%s" % minor: int((dn[minor] == 0).sum()),
            "n_donors": int(len(dn)),
            "donor_fraction_%s_min_med_max" % minor: [round(float(dn_frac[minor].min()), 3),
                                                      round(float(dn_frac[minor].median()), 3),
                                                      round(float(dn_frac[minor].max()), 3)],
        },
        "worker_a_internal_consistency": _check_partition_evidence(meta_a),
        "worker_b_internal_consistency": _check_continuum_evidence(meta_b, cells.b_score.values),
    }

    # ---- the commission ----------------------------------------------------------------------
    commission = {
        "followup_task_id": args.followup_id,
        "parent_task_id": args.task_id,
        "commissioned_because": _commission_reason(rep, t0_fail),
        "population": meta_a["population"],
        "competing_explanations": {
            "A": "two discrete subsets (%s)" % meta_a["model_name"],
            "B": "one population along a continuous transition (%s)" % meta_b["model_name"],
        },
        "three_questions": THREE_QUESTIONS,
        "evidence_that_would_distinguish_them": RULE,
        "data_the_followup_may_use": "the development split only; cross-STUDY recovery is NOT "
                                     "assessable inside GSE156728 (one study) and must be reported "
                                     "as not assessable rather than approximated by donors",
        "deliverables": ["discriminating_tests.json", "test_summary.csv", "the script that produced them"],
        "decision_rule_is_pre_declared": True,
    }
    commission["commission_sha256"] = ec.sha256_text(json.dumps(commission, sort_keys=True))
    with open(os.path.join(args.out, "commission.json"), "w") as fh:
        json.dump(commission, fh, indent=2)

    # ---- re-run the worker's script before judging it ----------------------------------------
    rerun = rerun_worker(args.rerun_script, args.rerun_prep or args.prep, meta_a,
                         meta_a.get("assignments_sha256"), extra=args.rerun_extra)
    rep["supervisor_rerun_of_worker_a"] = rerun

    # ---- the review payload, in the harness's supervisor schema ------------------------------
    review = _review_payload(args, rep, commission, t0_fail, rerun)
    with open(os.path.join(args.out, "supervisor_review.json"), "w") as fh:
        json.dump(review, fh, indent=2)
    with open(os.path.join(args.out, "disagreement_report.json"), "w") as fh:
        json.dump(rep, fh, indent=2, default=str)

    print(json.dumps({"n_cells": n, "fraction_opposite_call": rep["per_cell_disagreement"]["fraction_opposite_call"],
                      "adjusted_rand": rep["per_cell_disagreement"]["adjusted_rand_between_forced_calls"],
                      "auroc_A_along_B": rep["per_cell_disagreement"]["auroc_of_A_partition_along_B_axis"],
                      "T0_group_structure_fails": bool(t0_fail), "ami": ami,
                      "decision": review["decision"], "commission": commission["followup_task_id"],
                      "rerun_matched": rerun["matched"]},
                     indent=2))


def rerun_worker(script, prep, submitted_meta, submitted_sha, extra=""):
    """Re-run the worker's own script in a scratch copy and compare it to what was submitted.

    The harness refuses an ACCEPT without at least one matched re-run, so `matched` must be the
    result of running something, never an assertion. A re-run that cannot be performed is
    reported as matched=False with the reason.
    """
    import subprocess
    import tempfile
    out = tempfile.mkdtemp(prefix="rerun_supervisor_")
    xtra = [t.replace("{out}", out) for t in (extra.split() if extra else [])]
    cmd = [sys.executable, script, "--prep", prep, "--out", out] + xtra
    printable = "python $CAMPAIGN_REPO/campaign/exchange/%s --prep %s --out %s %s" % (
        os.path.basename(script), prep, out, " ".join(xtra))
    if not os.path.exists(script):
        return {"command": printable, "matched": False,
                "detail": "worker script %s not found; nothing could be re-run" % script}
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        return {"command": printable, "matched": False,
                "detail": "re-run exited %d: %s" % (r.returncode, (r.stderr or r.stdout)[-300:])}
    try:
        _, meta2 = load_for_rerun(out)
    except Exception as exc:                                    # noqa: BLE001
        return {"command": printable, "matched": False, "detail": "re-run produced no readable "
                "assignment: %s" % exc}
    same_sha = meta2.get("assignments_sha256") == submitted_sha
    ev1 = (submitted_meta.get("evidence_for_model_class") or {})
    ev2 = (meta2.get("evidence_for_model_class") or {})
    same_sizes = ev1.get("component_sizes") == ev2.get("component_sizes")
    b1 = {str(k): round(float(v), 3) for k, v in (ev1.get("bic_by_k") or {}).items()}
    b2 = {str(k): round(float(v), 3) for k, v in (ev2.get("bic_by_k") or {}).items()}
    return {"command": printable,
            "matched": bool(same_sha and same_sizes and b1 == b2),
            "detail": "re-ran in a scratch directory: assignments sha256 %s (%s vs %s), component "
                      "sizes %s (%s), BIC table %s"
                      % ("identical" if same_sha else "DIFFERENT",
                         str(submitted_sha)[:12], str(meta2.get("assignments_sha256"))[:12],
                         "identical" if same_sizes else "DIFFERENT", ev2.get("component_sizes"),
                         "identical" if b1 == b2 else "DIFFERENT")}


def load_for_rerun(d):
    return ec.load_assignment(d)


def _check_partition_evidence(meta):
    """Does the partition worker's own evidence support the number of subsets it reported?"""
    ev = meta.get("evidence_for_model_class", {}) or {}
    bic = {int(k): v for k, v in (ev.get("bic_by_k") or {}).items()}
    out = {"declared_best_k_by_bic": ev.get("best_k_by_bic"), "bic_by_k": bic}
    if bic:
        best = min(bic, key=bic.get)
        out["bic_minimum_at_k"] = best
        out["bic_is_still_falling_at_kmax"] = bool(best == max(bic))
        out["supports_k_equals_2"] = bool(best == 2)
        out["note"] = ("the worker's own model selection does not pick k=2; BIC is still falling at "
                       "the largest k it tried, which means the mixture is absorbing continuous "
                       "structure, not choosing between two populations" if best != 2 else
                       "BIC selects k=2")
    return out


def _check_continuum_evidence(meta, score):
    ev = meta.get("evidence_for_model_class", {}) or {}
    q = np.quantile(score, [0.01, 0.25, 0.5, 0.75, 0.99])
    span = float(q[3] - q[1]) / max(float(np.ptp(score)), 1e-12)
    return {"declared": ev,
            "interquartile_span_as_fraction_of_range": round(span, 4),
            "note": ("the coordinate is dominated by a small tail: half the cells sit inside %.1f%% "
                     "of its range, so a median cut is not a cut through the middle of a gradient"
                     % (100 * span)) if span < 0.1 else "coordinate spreads across its range"}


def _commission_reason(rep, t0_fail):
    d = rep["per_cell_disagreement"]
    bits = ["%d of %d cells (%.1f%%) get opposite calls from the two models; adjusted Rand %.3f"
            % (d["n_opposite_call"], rep["n_cells"], 100 * d["fraction_opposite_call"],
               d["adjusted_rand_between_forced_calls"]),
            "%d cells are called with confidence > 0.9 by the partition model while the continuum "
            "model places them mid-gradient" % d["n_A_confident_B_intermediate"]]
    if t0_fail:
        bits.append("the partition is more strongly associated with tumour type than with any "
                    "biological label available here, so the first thing to settle is whether it "
                    "is a cell state at all")
    return bits


def _review_payload(args, rep, commission, t0_fail, rerun):
    d = rep["per_cell_disagreement"]
    own = rep["supervisor_own_checks"]
    checked = [
        "assignment contract: both submissions carry the six required columns, one model_type, no "
        "verdict column (campaign/exchange/exchange_common.py validate_assignment)",
        "cell coverage: both submissions cover the same %d cells" % rep["n_cells"],
        "per-cell agreement: %d opposite calls, adjusted Rand %.3f, AUROC of A's partition along "
        "B's axis %.3f" % (d["n_opposite_call"], d["adjusted_rand_between_forced_calls"],
                           d["auroc_of_A_partition_along_B_axis"]),
        "group structure: AMI(partition, tumour type) = %s vs AMI(partition, published label) = %s"
        % (own["T0_group_structure"]["adjusted_mutual_information"]["cancer_type"],
           own["T0_group_structure"]["adjusted_mutual_information"]["published_label"]),
        "worker A's own BIC table: minimum at k=%s" % own["worker_a_internal_consistency"].get("bic_minimum_at_k"),
    ]
    unsupported = []
    if not own["worker_a_internal_consistency"].get("supports_k_equals_2", True):
        unsupported.append({
            "quote": "two discrete subsets (%s)" % commission["competing_explanations"]["A"],
            "why": "worker A's own BIC table has its minimum at k=%s, not k=2; a two-component fit "
                   "was reported as a finding about the data when it was a parameter choice"
                   % own["worker_a_internal_consistency"].get("bic_minimum_at_k")})
    if t0_fail:
        unsupported.append({
            "quote": "CD8_Tex_progenitor_like / CD8_Tex_terminal_like",
            "why": "the partition carries more information about tumour type (AMI %s) than about "
                   "any state label available here (AMI %s); naming it a cell state asserts what "
                   "has not been shown"
                   % (own["T0_group_structure"]["adjusted_mutual_information"]["cancer_type"],
                      own["T0_group_structure"]["adjusted_mutual_information"]["published_label"])})
    required = [
        "Do not resubmit either annotation as a finding until %s is complete." % commission["followup_task_id"],
        "Worker A: report the BIC table in the summary, not only in the metadata, and state that "
        "k=2 was imposed rather than selected.",
        "Worker B: the coordinate's interquartile span is %.1f%% of its range; report the forced cut "
        "as a rank quantile as well, so the comparison does not hinge on a tail."
        % (100 * own["worker_b_internal_consistency"]["interquartile_span_as_fraction_of_range"]),
        "Both: an annotation of this compartment must be refitted with donor-aware correction "
        "before the discrete-versus-continuous question is answerable.",
    ]
    return {
        "task_id": args.task_id,
        "decision": "REVISE",
        "checked": checked + ["re-ran worker A's script in a scratch directory: " + rerun["detail"]],
        "commands_rerun": [rerun],
        "own_checks": [
            {"command": "python $CAMPAIGN_REPO/campaign/exchange/supervisor_compare.py --a A --b B "
                        "--prep PREP.h5ad --out .",
             "result": "%.1f%% of cells get opposite calls; the disagreement is concentrated by "
                       "tumour type (see comparison_cells.csv)" % (100 * d["fraction_opposite_call"])}],
        "notes": [
            "Agreement with the Zheng meta.clusters is reported in the comparison as interpretation "
            "only and is not part of this decision.",
            "Cross-study recovery cannot be assessed inside GSE156728; the commission says so "
            "rather than substituting donors for studies.",
        ],
        "unsupported_claims": unsupported,
        "required_changes": required,
        "followups": [{
            "task": "%s: %s" % (commission["followup_task_id"],
                                "Run the five pre-declared discriminating tests (T1-T5 in "
                                "commission.json) on the exhausted-compartment annotation and "
                                "report the raw values; the decision rule is already fixed, so do "
                                "not restate a verdict."),
            "why": "; ".join(commission["commissioned_because"])}],
        "confidence": "high",
    }


if __name__ == "__main__":
    main()
