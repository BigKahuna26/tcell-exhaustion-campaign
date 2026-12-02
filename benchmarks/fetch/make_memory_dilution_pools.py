#!/usr/bin/env python
"""Rebuild the frozen memory-dilution pools (benchmark criterion C4, Tpex vs memory/effector).

Reads the staged h5ads (run fetch_GSE286827.py and fetch_GSE266919.py first) and writes
memory_dilution_pools.csv with one row per cell: pool, dataset, cell_id, donor_id, source_label, truth_class.

  A_cross_cohort_50pct   all 16,599 GSE286827 tumour-specific CD8 (Tpex1/Tpex2 -> tpex, Tex -> tex,
                         HSP+/IFN+/Prolif -> other_tumour_specific) + an equal number of GSE266919
                         memory negatives drawn from Subset in {CD8_Tn-CCR7, CD8_Tem-CCL4} (seed 20261207)
  B_within_cohort_50pct  batch-matched control: every GSE286827 CD8 cell with cd8t_subcluster == 'Tmem'
                         that is NOT in the tumour-specific subset + an equal number of tumour-specific cells
                         sampled within each tpex_subcluster
  C_tcm_label_sensitivity GSE266919 CD8_Tcm-CXCR4 cells, scored separately (low SELL/CCR7, high CXCL13
                         detection: not a trusted memory class)
Excluded from all negatives: CD8_Tsem-EOMES (described by the authors as TCF7+ stem-like effector memory,
plausibly overlapping Tpex biology), MAIT, Teff, Tex*, Tisg, Tstr.

Metric (for the scorer): fraction of memory_negative cells a method calls Tpex (lower is better), reported
with Tpex recall on the tpex cells of the same pool. A method that separates pool A by cohort but fails
pool B is exploiting batch, not biology.

Usage: python make_memory_dilution_pools.py --bench benchmarks --out memory_dilution_pools.csv
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

SEED = 20261207
TRUTH = {"Tpex1": "tpex", "Tpex2": "tpex", "Tex": "tex",
         "HSP+": "other_tumour_specific", "IFN+": "other_tumour_specific", "Prolif": "other_tumour_specific"}


def rows(obs, dataset, labcol, cls, pool):
    lab = obs[labcol].astype(str)
    return pd.DataFrame({"pool": pool, "dataset": dataset, "cell_id": obs.index.astype(str),
                         "donor_id": obs["donor_id"].astype(str).values, "source_label": lab.values,
                         "truth_class": cls if isinstance(cls, str) else lab.map(cls).values})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bench", default="benchmarks")
    ap.add_argument("--out", default="memory_dilution_pools.csv")
    a = ap.parse_args()
    b = Path(a.bench)
    ts = ad.read_h5ad(b / "GSE286827/GSE286827_TumorSpecific_CD8T.h5ad", backed="r").obs
    al = ad.read_h5ad(b / "GSE286827/GSE286827_CD8T_all.h5ad", backed="r").obs
    g9 = ad.read_h5ad(b / "GSE266919/GSE266919_CD8T.h5ad", backed="r").obs
    rng = np.random.default_rng(SEED)

    mem_a = g9[g9["Subset"].astype(str).isin(["CD8_Tn-CCR7", "CD8_Tem-CCL4"])]
    pick_a = mem_a.iloc[np.sort(rng.choice(len(mem_a), size=len(ts), replace=False))]
    A = pd.concat([rows(ts, "GSE286827_TumorSpecific_CD8T", "tpex_subcluster", TRUTH, "A_cross_cohort_50pct"),
                   rows(pick_a, "GSE266919_CD8T", "Subset", "memory_negative", "A_cross_cohort_50pct")])

    mem_b = al[(al["cd8t_subcluster"].astype(str) == "Tmem") & (~al["in_tumor_specific_subset"].astype(bool))]
    frac = len(mem_b) / len(ts)
    pick_b = []
    for _, grp in ts.groupby(ts["tpex_subcluster"].astype(str), observed=True):
        k = int(round(len(grp) * frac))
        pick_b.append(grp.iloc[np.sort(rng.choice(len(grp), size=k, replace=False))])
    pick_b = pd.concat(pick_b)
    B = pd.concat([rows(pick_b, "GSE286827_TumorSpecific_CD8T", "tpex_subcluster", TRUTH, "B_within_cohort_50pct"),
                   rows(mem_b, "GSE286827_CD8T_all", "cd8t_subcluster", "memory_negative", "B_within_cohort_50pct")])

    C = rows(g9[g9["Subset"].astype(str) == "CD8_Tcm-CXCR4"], "GSE266919_CD8T", "Subset",
             "tcm_low_confidence", "C_tcm_label_sensitivity")
    P = pd.concat([A, B, C], ignore_index=True)
    P.to_csv(a.out, index=False)
    print(P.groupby(["pool", "truth_class"]).size().to_string())


if __name__ == "__main__":
    main()
