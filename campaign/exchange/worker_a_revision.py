#!/usr/bin/env python
"""Worker A's revision: act on the supervisor's resolution, then say what changed.

Two stages, because the exchange had two rounds.

  --stage refit     the resolution was DEFINITION_REJECTED. Rebuild the embedding with
                    donor-aware correction (per-donor centring of the scaled gene matrix, which
                    removes donor-level location shifts without touching within-donor structure),
                    refit the same model class, and resubmit. The method changed; the model class
                    did not, so the comparison with worker B stays meaningful.

  --stage finalise  the resolution was PRESERVE_UNCERTAINTY. Keep the graded score as the primary
                    annotation and add an explicit unresolved band for the cells the evidence
                    cannot place, instead of giving every cell a hard call.

Both stages write a revision_report.json comparing the new assignment to the previous one cell by
cell, so "what the exchange changed" is a number rather than a claim.

Usage:
    python worker_a_revision.py --stage refit --prep PREP.h5ad --previous WORKER_A_DIR \
        --resolution resolution_round1.json --out OUTDIR --prep-out PREP_R2.h5ad
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score
from sklearn.mixture import GaussianMixture

import exchange_common as ec

PROGENITOR_MARKERS = ["TCF7", "SLAMF6", "IL7R", "CCR7"]
TERMINAL_MARKERS = ["HAVCR2", "ENTPD1", "TOX", "LAG3"]
UNRESOLVED_POSTERIOR = 0.90


def marker_axis(adata, mask):
    raw = adata.raw.to_adata() if adata.raw is not None else adata
    raw = raw[mask]
    def mscore(genes):
        g = [x for x in genes if x in raw.var_names]
        if not g:
            return np.zeros(raw.n_obs)
        M = raw[:, g].X
        M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
        return np.asarray(M).mean(1)
    return mscore(PROGENITOR_MARKERS) - mscore(TERMINAL_MARKERS)


def donor_centre(X, donors):
    """Remove each donor's mean from every gene: a fixed-effect correction for donor location."""
    X = np.asarray(X, float).copy()
    for d in pd.unique(donors):
        m = donors == d
        X[m] -= X[m].mean(0)
    return X


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["refit", "finalise"], required=True)
    ap.add_argument("--prep", required=True)
    ap.add_argument("--previous", required=True, help="the previous submission dir")
    ap.add_argument("--resolution", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--prep-out", default=None, help="where to write the corrected embedding (refit)")
    ap.add_argument("--pcs", type=int, default=15)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--kmax", type=int, default=6)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    with open(a.resolution) as fh:
        res = json.load(fh)
    prev, prev_meta = ec.load_assignment(a.previous)

    import anndata as ad
    adata = ad.read_h5ad(a.prep)
    inpop = adata.obs["in_population"].to_numpy().astype(bool)
    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    prev = prev.set_index("cell_id").loc[obs.index[inpop]]

    if a.stage == "refit":
        if res.get("resolution") != "DEFINITION_REJECTED":
            raise SystemExit("--stage refit answers DEFINITION_REJECTED, not %r" % res.get("resolution"))
        if not a.prep_out:
            raise SystemExit("--prep-out is required for --stage refit")
        X = adata.X
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        donors_all = obs["donor_id"].astype(str).to_numpy()
        Xc = donor_centre(X, donors_all)
        P = PCA(n_components=adata.obsm["X_pca"].shape[1], random_state=a.seed).fit_transform(Xc)
        new = adata.copy()
        new.X = Xc
        new.obsm["X_pca"] = P
        new.uns["prep"] = dict(adata.uns.get("prep", {}),
                               correction="per-donor centring of the scaled gene matrix, then PCA",
                               corrected_by="worker_a_revision.py --stage refit")
        new.write_h5ad(a.prep_out)
        work, used_prep = new, a.prep_out
        correction = "per-donor centring of the scaled gene matrix (donor fixed effect removed), then PCA"
    else:
        if res.get("resolution") not in ("PRESERVE_UNCERTAINTY", "DEFINITION_REJECTED_FINAL"):
            raise SystemExit("--stage finalise answers PRESERVE_UNCERTAINTY or "
                             "DEFINITION_REJECTED_FINAL, not %r" % res.get("resolution"))
        work, used_prep = adata, a.prep
        correction = "none; the embedding is the one the previous round was fitted in"

    Xp = np.asarray(work.obsm["X_pca"][:, : a.pcs], dtype=float)[inpop]
    bic = {}
    for k in range(1, a.kmax + 1):
        bic[k] = float(GaussianMixture(n_components=k, covariance_type="full", random_state=a.seed,
                                       n_init=3, max_iter=500).fit(Xp).bic(Xp))
    gm = GaussianMixture(n_components=2, covariance_type="full", random_state=a.seed, n_init=10,
                         max_iter=1000).fit(Xp)
    post = gm.predict_proba(Xp)
    comp = post.argmax(1)

    prog = marker_axis(work, inpop)
    prog_comp = int(np.argmax([prog[comp == c].mean() for c in (0, 1)]))
    names = {prog_comp: "CD8_Tex_progenitor_like", 1 - prog_comp: "CD8_Tex_terminal_like"}
    hard = np.array([names[c] for c in comp])
    w, _ = ec.lda_axis(Xp, comp)
    proj = Xp @ w
    if np.corrcoef(proj, prog)[0, 1] < 0:
        proj = -proj
    score = ec.unit_scale(proj)

    label = hard.copy()
    n_unresolved = 0
    if a.stage == "finalise":
        band = post.max(1) < UNRESOLVED_POSTERIOR
        label = np.where(band, "CD8_Tex_unresolved", hard)
        n_unresolved = int(band.sum())

    df = pd.DataFrame({"cell_id": obs.index[inpop], "label": label, "model_type": "partition",
                       "score": score, "confidence": post.max(1), "forced_binary_call": hard})
    meta = {
        "model_type": "partition",
        "model_name": "GaussianMixture(k=2, full) on PCA[:%d] of the %s embedding" % (a.pcs, "donor-centred"
                      if a.stage == "refit" else "previous"),
        "population": prev_meta["population"],
        "axis_description": prev_meta["axis_description"],
        "forced_cut": "the mixture's own decision boundary (posterior 0.5)",
        "forced_cut_is_arbitrary": False,
        "forced_cut_rationale": "the boundary is the model's parameter",
        "evidence_for_model_class": {
            "bic_by_k": bic, "best_k_by_bic": int(min(bic, key=bic.get)),
            "component_sizes": {names[c]: int((comp == c).sum()) for c in (0, 1)},
            "n_unresolved_band": n_unresolved,
            "unresolved_rule": ("posterior < %.2f" % UNRESOLVED_POSTERIOR) if a.stage == "finalise" else None,
            "k_was_imposed_not_selected": bool(min(bic, key=bic.get) != 2),
        },
        "input_sha256": ec.sha256_file(used_prep), "seed": a.seed, "n_cells": int(len(df)),
        "n_pcs_used": a.pcs,
        "primary_annotation": ("score (graded); the discrete labels are not established as cell "
                               "states and are kept only as forced_binary_call"
                               if res.get("resolution") == "DEFINITION_REJECTED_FINAL" else "label"),
        "revision_of": prev_meta.get("assignments_sha256"),
        "responding_to_resolution": res.get("resolution"),
        "correction_applied": correction,
    }
    ec.write_assignment(df, meta, a.out)

    donors = obs.loc[obs.index[inpop], "donor_id"].astype(str).to_numpy()
    cancers = obs.loc[obs.index[inpop], "cancer_type"].astype(str).to_numpy()
    pub = obs.loc[obs.index[inpop], "meta.cluster"].astype(str).to_numpy()
    changed = (prev.forced_binary_call.to_numpy() != hard)
    report = {
        "stage": a.stage, "responding_to": res.get("resolution"),
        "required_changes_acted_on": res.get("required_changes"),
        "method_change": correction,
        "n_cells": int(len(df)),
        "n_cells_whose_side_changed": int(changed.sum()),
        "fraction_whose_side_changed": round(float(changed.mean()), 4),
        "ari_new_vs_previous": round(float(adjusted_rand_score(prev.forced_binary_call, hard)), 4),
        "component_sizes_before": (prev_meta.get("evidence_for_model_class") or {}).get("component_sizes"),
        "component_sizes_after": meta["evidence_for_model_class"]["component_sizes"],
        "bic_before": (prev_meta.get("evidence_for_model_class") or {}).get("bic_by_k"),
        "bic_after": bic,
        "ami_vs_donor_before": round(float(adjusted_mutual_info_score(donors, prev.label)), 4),
        "ami_vs_donor_after": round(float(adjusted_mutual_info_score(donors, hard)), 4),
        "ami_vs_cancer_type_before": round(float(adjusted_mutual_info_score(cancers, prev.label)), 4),
        "ami_vs_cancer_type_after": round(float(adjusted_mutual_info_score(cancers, hard)), 4),
        "ami_vs_published_label_before": round(float(adjusted_mutual_info_score(pub, prev.label)), 4),
        "ami_vs_published_label_after": round(float(adjusted_mutual_info_score(pub, hard)), 4),
        "mean_confidence_before": round(float(prev.confidence.mean()), 4),
        "mean_confidence_after": round(float(post.max(1).mean()), 4),
        "n_unresolved_band": n_unresolved,
        "note": "published-label AMI is reported for interpretation only; it is not a pass condition",
    }
    with open(os.path.join(a.out, "revision_report.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
