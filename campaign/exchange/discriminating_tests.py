#!/usr/bin/env python
"""The commissioned follow-up: the five tests that distinguish two subsets from one continuum.

Run by the worker on the task the supervisor commissioned. It reads `commission.json`, verifies
that the decision rule has not been edited since it was written (sha256 over the commission with
its own hash field removed), computes RAW VALUES only, and writes them out. It does not decide
anything: `supervisor_resolve.py` applies the pre-declared rule. That separation is the same one
the Stage 3 gate enforces -- a worker reports values, a reviewer computes conclusions.

Tests, mapped to the campaign's three questions:

  T0  group structure            is the partition a cell state or a donor/tumour-type split?
  T1  held-out transfer          Q1: define on some donors, apply UNCHANGED to the rest
  T2  evidence beyond the        Q2: drop the genes that define the axis, then try to separate the
      defining genes                 subset from terminal cells AND from cytotoxic effectors
  T3  held-out unimodality       Q3: Silverman critical-bandwidth test on held-out donors
  T4  silhouette vs null         Q3: against draws from one continuous population
  T5  donor bootstrap            Q3: does the partition survive resampling donors?

Usage:
    python discriminating_tests.py --prep PREP.h5ad --assignments WORKER_DIR \
        --commission COMMISSION.json --out OUTDIR [--seed 0]
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score, roc_auc_score, silhouette_score

import exchange_common as ec


def verify_commission(path):
    with open(path) as fh:
        c = json.load(fh)
    stated = c.pop("commission_sha256", None)
    got = ec.sha256_text(json.dumps(c, sort_keys=True))
    c["commission_sha256"] = stated
    return c, {"stated": stated, "recomputed": got, "matches": bool(stated == got)}


def donor_split(donors, seed=0, frac_train=0.6):
    """Split DONORS (not cells) into train/test, balanced on cell count."""
    rng = np.random.default_rng(seed)
    counts = pd.Series(donors).value_counts()
    order = list(counts.index)
    rng.shuffle(order)
    train, test, ntr, nte = [], [], 0, 0
    for d in order:
        if ntr <= frac_train / (1 - frac_train) * nte:
            train.append(d); ntr += counts[d]
        else:
            test.append(d); nte += counts[d]
    return sorted(train), sorted(test)


def margin_occupancy(p, lo=0.1, hi=0.9):
    p = np.asarray(p, float)
    return float(np.mean((p > lo) & (p < hi)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True)
    ap.add_argument("--assignments", required=True, help="the partition worker's submission dir")
    ap.add_argument("--commission", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--pcs", type=int, default=15)
    ap.add_argument("--n-defining-genes", type=int, default=200)
    ap.add_argument("--n-boot", type=int, default=100)
    ap.add_argument("--n-null", type=int, default=50)
    ap.add_argument("--silhouette-cells", type=int, default=3000)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    commission, chash = verify_commission(a.commission)
    if not chash["matches"]:
        raise SystemExit("commission.json has changed since it was issued (%s != %s); the decision "
                         "rule must be fixed before the evidence is collected"
                         % (chash["stated"], chash["recomputed"]))

    import anndata as ad
    adata = ad.read_h5ad(a.prep)
    inpop = adata.obs["in_population"].to_numpy().astype(bool)
    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)

    A, meta_a = ec.load_assignment(a.assignments)
    A = A.set_index("cell_id").loc[obs.index[inpop]]
    lab = A.label.to_numpy()
    classes = sorted(set(lab))
    y = (lab == classes[1]).astype(int)

    X_all = np.asarray(adata.obsm["X_pca"][:, : a.pcs], dtype=float)
    X = X_all[inpop]
    donors = obs.loc[obs.index[inpop], "donor_id"].astype(str).to_numpy()
    cancers = obs.loc[obs.index[inpop], "cancer_type"].astype(str).to_numpy()
    res = {"commission": {"followup_task_id": commission.get("followup_task_id"),
                          "hash_check": chash},
           "input": {"prep_sha256": ec.sha256_file(a.prep), "n_cells": int(inpop.sum()),
                     "n_donors": int(pd.unique(donors).size), "n_cancer_types": int(pd.unique(cancers).size),
                     "assignments_sha256": meta_a.get("assignments_sha256"),
                     "model": meta_a.get("model_name")},
           "seed": a.seed}

    # ---------------------------------------------------------------- T0 group structure
    res["T0_group_structure"] = {
        "ami_partition_vs_donor": round(float(adjusted_mutual_info_score(donors, lab)), 4),
        "ami_partition_vs_cancer_type": round(float(adjusted_mutual_info_score(cancers, lab)), 4),
        "ami_partition_vs_published_label": round(float(adjusted_mutual_info_score(
            obs.loc[obs.index[inpop], "meta.cluster"].astype(str).to_numpy(), lab)), 4),
        "note": "published labels appear here as an optional comparison, never as a pass condition",
    }

    # ---------------------------------------------------------------- one-continuum null
    # One multivariate Gaussian matched to the observed mean and covariance: a single population
    # with the same spread and correlations. Used as the reference for T1's margin occupancy and
    # for T4's silhouette.
    mu, cov = X.mean(0), np.cov(X.T)
    null_sil, null_margin = [], []
    nsub = min(a.silhouette_cells, len(X))
    for i in range(a.n_null):
        r = np.random.default_rng(a.seed + 1000 + i)
        Z = r.multivariate_normal(mu, cov, size=nsub)
        km = KMeans(n_clusters=2, n_init=5, random_state=a.seed).fit(Z)
        null_sil.append(float(silhouette_score(Z, km.labels_)))
        # transfer the same way T1 does: fit on half the null cells, apply to the other half
        h = nsub // 2
        lr = LogisticRegression(max_iter=2000).fit(Z[:h], km.labels_[:h])
        null_margin.append(margin_occupancy(lr.predict_proba(Z[h:])[:, 1]))
    null_margin_p5 = float(np.percentile(null_margin, 5))
    null_sil_p95 = float(np.percentile(null_sil, 95))

    # ---------------------------------------------------------------- T1 held-out transfer
    tr_d, te_d = donor_split(donors, seed=a.seed)
    tr = np.isin(donors, tr_d)
    te = ~tr
    clf = LogisticRegression(max_iter=4000).fit(X[tr], y[tr])
    p_te = clf.predict_proba(X[te])[:, 1]
    pred_te = (p_te > 0.5).astype(int)
    km_te = KMeans(n_clusters=2, n_init=10, random_state=a.seed).fit(X[te])
    per_donor = []
    for d in te_d:
        m = donors[te] == d
        if m.sum() < 20:
            continue
        f = float(pred_te[m].mean())
        per_donor.append({"donor": d, "n_cells": int(m.sum()), "fraction_class1": round(f, 4),
                          "both_subsets_present_at_5pct": bool(0.05 <= f <= 0.95)})
    loco = []
    for c in sorted(set(cancers)):
        m = cancers == c
        if m.sum() < 50 or (~m).sum() < 200:
            loco.append({"cancer_type": c, "n_cells": int(m.sum()), "assessable": False})
            continue
        lr = LogisticRegression(max_iter=4000).fit(X[~m], y[~m])
        pp = lr.predict_proba(X[m])[:, 1]
        loco.append({"cancer_type": c, "n_cells": int(m.sum()), "assessable": True,
                     "fraction_class1": round(float((pp > 0.5).mean()), 4),
                     "margin_occupancy": round(margin_occupancy(pp), 4),
                     "both_subsets_present_at_5pct": bool(0.05 <= float((pp > 0.5).mean()) <= 0.95)})
    assessable = [d for d in per_donor if d["n_cells"] >= 20]
    res["T1_holdout_transfer"] = {
        "n_train_donors": len(tr_d), "n_test_donors": len(te_d),
        "n_train_cells": int(tr.sum()), "n_test_cells": int(te.sum()),
        "margin_occupancy_heldout": round(margin_occupancy(p_te), 4),
        "one_continuum_null_margin_occupancy_p5": round(null_margin_p5, 4),
        "one_continuum_null_margin_occupancy_mean": round(float(np.mean(null_margin)), 4),
        "ari_transferred_vs_denovo_kmeans_in_heldout": round(
            float(adjusted_rand_score(pred_te, km_te.labels_)), 4),
        "fraction_heldout_donors_with_both_subsets": round(
            float(np.mean([d["both_subsets_present_at_5pct"] for d in assessable])), 4) if assessable else None,
        "n_heldout_donors_assessed": len(assessable),
        "per_donor": per_donor,
        "leave_one_cancer_type_out": loco,
        "cross_study_recovery": "NOT ASSESSABLE: GSE156728 is a single study; donors and tumour "
                                "types are the only held-out groups available on the development "
                                "split, and they are not a substitute for an untouched study",
    }

    # ------------------------------------------- T2 evidence beyond the defining genes
    Xg = adata.X
    Xg = Xg.toarray() if hasattr(Xg, "toarray") else np.asarray(Xg)
    score_a = A.score.to_numpy()
    xs = Xg[inpop]
    xc = xs - xs.mean(0)
    sc_c = score_a - score_a.mean()
    denom = (np.linalg.norm(xc, axis=0) * np.linalg.norm(sc_c))
    r = np.divide(xc.T @ sc_c, np.where(denom == 0, np.inf, denom))
    defining = np.argsort(-np.abs(r))[: a.n_defining_genes]
    keep = np.setdiff1d(np.arange(Xg.shape[1]), defining)
    P2 = PCA(n_components=a.pcs, random_state=a.seed).fit_transform(Xg[:, keep])
    eff = (~inpop)
    groups = {"subset_%s" % classes[0]: np.where(inpop)[0][lab == classes[0]],
              "subset_%s" % classes[1]: np.where(inpop)[0][lab == classes[1]],
              "cytotoxic_effectors": np.where(eff)[0]}
    donors_all = obs["donor_id"].astype(str).to_numpy()

    def cv_auroc(i0, i1):
        """Donor-grouped 3-fold AUROC separating two cell groups in the reduced gene space."""
        idx = np.concatenate([i0, i1])
        yy = np.concatenate([np.zeros(len(i0)), np.ones(len(i1))])
        dd = donors_all[idx]
        uds = pd.unique(dd)
        rr = np.random.default_rng(a.seed)
        fold = {d: i % 3 for i, d in enumerate(rr.permutation(uds))}
        f = np.array([fold[d] for d in dd])
        aucs = []
        for k in range(3):
            trn, tst = f != k, f == k
            if len(set(yy[trn])) < 2 or len(set(yy[tst])) < 2:
                continue
            m = LogisticRegression(max_iter=4000).fit(P2[idx][trn], yy[trn])
            aucs.append(float(roc_auc_score(yy[tst], m.predict_proba(P2[idx][tst])[:, 1])))
        return round(float(np.mean(aucs)), 4) if aucs else None

    res["T2_evidence_beyond_defining_genes"] = {
        "n_genes_total": int(Xg.shape[1]), "n_defining_genes_dropped": int(len(defining)),
        "top_defining_genes": list(adata.var_names[defining][:15]),
        "n_effector_cells": int(eff.sum()),
        "effector_clusters": list(adata.uns.get("prep", {}).get("extra_clusters", [])),
        "auroc_subset_vs_terminal": cv_auroc(groups["subset_%s" % classes[0]],
                                             groups["subset_%s" % classes[1]]),
        "auroc_subset0_vs_effectors": cv_auroc(groups["subset_%s" % classes[0]],
                                               groups["cytotoxic_effectors"]),
        "auroc_subset1_vs_effectors": cv_auroc(groups["subset_%s" % classes[1]],
                                               groups["cytotoxic_effectors"]),
        "classes": classes,
        "cv": "3-fold, folds grouped by donor so no donor is in both train and test",
    }

    # ---------------------------------------------------------------- T3 held-out unimodality
    w, _ = ec.lda_axis(X[tr], y[tr])
    proj_te = X[te] @ w
    res["T3_holdout_unimodality"] = dict(
        ec.silverman_test(proj_te, n_modes=1, n_boot=200, seed=a.seed),
        axis="Fisher discriminant fitted on %d training-donor cells, applied to %d held-out-donor "
             "cells" % (int(tr.sum()), int(te.sum())),
        bimodality_coefficient_heldout=round(float(_bc(proj_te)), 4))
    # the same test on the training cells, where the axis WAS fitted, for contrast
    res["T3_holdout_unimodality"]["in_sample_p_value_for_contrast"] = ec.silverman_test(
        X[tr] @ w, n_modes=1, n_boot=200, seed=a.seed)["p_value"]

    # ---------------------------------------------------------------- T4 silhouette vs null
    sub = rng.choice(len(X), size=nsub, replace=False)
    km_obs = KMeans(n_clusters=2, n_init=10, random_state=a.seed).fit(X[sub])
    res["T4_silhouette_vs_one_population_null"] = {
        "observed_silhouette_worker_labels": round(float(silhouette_score(X[sub], lab[sub])), 4),
        "observed_silhouette_kmeans_k2": round(float(silhouette_score(X[sub], km_obs.labels_)), 4),
        "null_silhouette_mean": round(float(np.mean(null_sil)), 4),
        "null_silhouette_p95": round(null_sil_p95, 4),
        "n_null_draws": a.n_null, "n_cells_subsampled": int(nsub),
        "null": "one multivariate Gaussian matched to the observed PC mean and covariance",
    }

    # ---------------------------------------------------------------- T5 donor bootstrap
    from sklearn.mixture import GaussianMixture
    uds = pd.unique(donors)
    aris, boundaries, sizes = [], [], []
    for b in range(a.n_boot):
        r = np.random.default_rng(a.seed + b)
        pick = r.choice(uds, size=len(uds), replace=True)
        idx = np.concatenate([np.where(donors == d)[0] for d in pick])
        gm = GaussianMixture(n_components=2, covariance_type="full", random_state=a.seed + b,
                             n_init=1, max_iter=300).fit(X[idx])
        pl = gm.predict(X)
        aris.append(float(adjusted_rand_score(lab, pl)))
        sizes.append(float(np.mean(pl == pl[0])))
        try:
            lr = LogisticRegression(max_iter=2000).fit(score_a.reshape(-1, 1), pl)
            if abs(lr.coef_[0][0]) > 1e-8:
                boundaries.append(float(-lr.intercept_[0] / lr.coef_[0][0]))
        except ValueError:
            pass
    rng_span = float(np.ptp(score_a))
    q1, q3 = (np.percentile(boundaries, [25, 75]) if boundaries else (np.nan, np.nan))
    res["T5_donor_bootstrap"] = {
        "n_bootstraps": a.n_boot, "unit_resampled": "donor",
        "median_ari_vs_original": round(float(np.median(aris)), 4),
        "ari_p25": round(float(np.percentile(aris, 25)), 4),
        "ari_p75": round(float(np.percentile(aris, 75)), 4),
        "boundary_iqr_as_fraction_of_axis_range": round(float((q3 - q1) / rng_span), 4) if boundaries else None,
        "n_boundaries_estimated": len(boundaries),
    }

    with open(os.path.join(a.out, "discriminating_tests.json"), "w") as fh:
        json.dump(res, fh, indent=2, default=str)

    rows = []
    for t, d in res.items():
        if not t.startswith("T") or not isinstance(d, dict):
            continue
        for k, v in d.items():
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                rows.append({"test": t, "metric": k, "value": v})
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "test_summary.csv"), index=False)
    print(json.dumps({k: v for k, v in res.items() if k.startswith("T")}, indent=2, default=str)[:4000])


def _bc(x):
    from scipy import stats as st
    x = np.asarray(x, float)
    n = len(x)
    g, k = st.skew(x), st.kurtosis(x, fisher=True)
    return (g ** 2 + 1) / (k + 3 * (n - 1) ** 2 / ((n - 2) * (n - 3)))


if __name__ == "__main__":
    main()
