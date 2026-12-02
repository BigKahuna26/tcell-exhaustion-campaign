#!/usr/bin/env python
"""Fetch + build GSE179994 CD8 T cells (Liu et al. 2022 Nat Cancer, NSCLC, anti-PD-1 + chemotherapy).

Paper: "Temporal single-cell tracing reveals clonal revival and expansion of precursor exhausted T cells
during anti-PD-1 therapy in lung cancer", Nat Cancer 2022, doi:10.1038/s43018-021-00292-8, PMID 35121991.

Output (in <out>/GSE179994/): GSE179994_CD8T.h5ad - CD8 T cells (metadata celltype == 'CD8') with raw
counts, author label `cluster` (Non-exhausted / Tex / Prolif. - the only CD8 state labels in the public
metadata) and per-cell scTCR (clone.id).
Donors P1, P10, P14, P15, P35 contribute 2,474 cells to the ProjecTILs human CD8 TIL reference
(CD8T_human_ref_v1, figshare 23608308); flagged in `donor_in_projectils_CD8T_human_ref_v1`.
ROLE: development (see benchmark_manifest.csv - it overlaps a development reference, so it cannot be
held out).

Usage: python fetch_GSE179994.py --raw raw --out benchmarks
"""
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # bench_common.py sits next to this script
import bench_common as bc  # noqa: E402

ACC = "GSE179994"
DOI = "10.1038/s43018-021-00292-8"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179994"
FILES = {  # as served by GEO
    "suppl/GSE179994_all.Tcell.rawCounts.rds.gz": "a0abd966fec8109c03605c1873e3627f",
    "suppl/GSE179994_Tcell.metadata.tsv.gz": "032a75d36b46c314251d55b401ec8a22",
    "suppl/GSE179994_all.scTCR.tsv.gz": "d497f04dfd71d57e414f14c7f35f29a6",
}
PROJECTILS_DONORS = {"P1", "P10", "P14", "P15", "P35"}  # GSM5444605/606/617/623/624/647 in CD8T_human_ref_v1


def main():
    args = bc.cli(__doc__)
    raw = Path(args.raw) / ACC
    work = Path(args.work or raw)
    out = Path(args.out) / ACC
    paths = {Path(k).name: bc.download(f"{BASE}/{k}", raw / Path(k).name, m) for k, m in FILES.items()}

    obj, skipped = bc.read_rds_tree(paths["GSE179994_all.Tcell.rawCounts.rds.gz"], workdir=work)
    assert not skipped, skipped
    X, cells, genes = bc.dgc_to_csr(obj)
    del obj
    md = pd.read_csv(paths["GSE179994_Tcell.metadata.tsv.gz"], sep="\t").set_index("cellid")
    assert set(md.index) == set(cells), "metadata and count cell ids differ"
    keep = md.index[md["celltype"] == "CD8"]
    pos = pd.Index(cells).get_indexer(keep)
    X = X[pos]
    md = md.loc[keep].copy()

    # keep genes detected in >=1 CD8 cell? No: keep the full deposited gene set (no silent filtering)
    tcr = pd.read_csv(paths["GSE179994_all.scTCR.tsv.gz"], sep="\t").drop_duplicates("CellName").set_index("CellName")
    t = tcr.reindex(md.index)
    md.insert(0, "dataset", ACC)
    md.insert(1, "donor_id", md["patient"].astype(str))
    md.insert(2, "sample_id", md["sample"].astype(str))
    md.insert(3, "tissue", "tumour")
    md.insert(4, "cancer_type", "NSCLC")
    md.insert(5, "author_label", md["cluster"].astype(object))
    md["timepoint"] = np.where(md["sample"].str.contains(".pre", regex=False), "pre", "post")
    md["tcr_clonotype"] = t["clone.id"].values
    md["tcr_cdr3_aa_TRA"] = t["CDR3(Alpha1)"].values
    md["tcr_cdr3_aa_TRB"] = t["CDR3(Beta1)"].values
    md["tcr_v_TRA"] = t["V_gene(Alpha1)"].values
    md["tcr_v_TRB"] = t["V_gene(Beta1)"].values
    has = md["tcr_clonotype"].notna()
    md["tcr_clone_size"] = np.nan
    md.loc[has, "tcr_clone_size"] = md[has].groupby(["donor_id", "tcr_clonotype"])["dataset"].transform("size").values
    md["donor_in_projectils_CD8T_human_ref_v1"] = md["donor_id"].isin(PROJECTILS_DONORS)

    var, n_dup = bc.unique_var_names(genes)
    adata = ad.AnnData(X=X, obs=bc.clean_obs(md), var=pd.DataFrame(index=var))
    rep = {"dataset": ACC, "subset": "CD8T", "paper_doi": DOI, "pmid": "35121991",
           "sources": {k: {"url": f"{BASE}/{k}", "md5": m} for k, m in FILES.items()},
           "label_column": "cluster", "duplicate_gene_symbols_renamed": n_dup,
           "n_cells_all_T": int(len(cells)), "n_cells_with_TCR": int(has.sum()),
           "projectils_overlap_donors": sorted(PROJECTILS_DONORS),
           "n_cells_from_projectils_overlap_donors": int(md["donor_in_projectils_CD8T_human_ref_v1"].sum()),
           "role": "development (overlaps the ProjecTILs human CD8 reference)"}
    bc.write_outputs(adata, out, f"{ACC}_CD8T", rep, ["cluster"])


if __name__ == "__main__":
    main()
