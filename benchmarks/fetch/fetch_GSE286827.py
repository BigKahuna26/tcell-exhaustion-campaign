#!/usr/bin/env python
"""Fetch + build GSE286827 (Cha et al. 2025 Cell Rep Med, HNSCC neoadjuvant durvalumab +/- tremelimumab).

Paper: "4-1BB+ Tregs and inhibitory progenitor exhausted T cells confer resistance to anti-PD-L1 and
anti-CTLA-4 combination therapy", Cell Rep Med 2025, doi:10.1016/j.xcrm.2025.102408, PMID 41045934.

Outputs (in <out>/GSE286827/):
  GSE286827_TumorSpecific_CD8T.h5ad  - TCR-selected tumour-specific CD8 T cells, author label
                                       `tpex_subcluster` (Tpex1 / Tpex2 / Tex / HSP+ / IFN+ / Prolif)
  GSE286827_CD8T_all.h5ad            - all CD8 T cells, author label `cd8t_subcluster`
                                       (CXCL13+Tex / GZMK+T / Tmem / Tdys / Tstr / Tprolif), with
                                       `in_tumor_specific_subset` and the tpex_subcluster carried over.
ROLE: HELD-OUT VALIDATION ONLY. Never use these labels to develop, tune or train a method.

Usage: python fetch_GSE286827.py --raw raw --out benchmarks
"""
from pathlib import Path

import anndata as ad
import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))  # bench_common.py sits next to this script
import bench_common as bc  # noqa: E402

ACC = "GSE286827"
DOI = "10.1016/j.xcrm.2025.102408"
BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286827"
FILES = {  # name: md5 of the file exactly as served by GEO (2024-12-15 upload)
    "suppl/GSE286827_countdata_TumorSpecific_CD8T.rds.gz": "acd7329664e7392928ba829704b1e93d",
    "suppl/GSE286827_metadata_TumorSpecific_CD8T.rds.gz": "c299eca57c6735093d150ab8683892ce",
    "suppl/GSE286827_countdata_CD8T.rds.gz": "f8fc388325aa3cf91860d9bb0a32b15f",
    "suppl/GSE286827_metadata_CD8T_TCR.rds.gz": "a2ada253f7ce88ec2b9f4eaf976f84e5",
}


def standardise(md: pd.DataFrame, label_col: str) -> pd.DataFrame:
    md = md.copy()
    md.insert(0, "dataset", ACC)
    md.insert(1, "donor_id", md["Patient"].astype(str))
    md.insert(2, "sample_id", md["batch"].astype(str))          # Patient_Time
    md.insert(3, "tissue", "tumour")                            # all biopsies are tumour
    md.insert(4, "cancer_type", "HNSCC")
    md.insert(5, "cancer_subsite", md["primary_site"].astype(str))
    md.insert(6, "author_label", md[label_col].astype(object))
    md["tcr_clonotype"] = md["CTstrict"].astype(object)         # scRepertoire CTstrict (patient-pooled)
    md["tcr_cdr3_aa"] = md["CTaa"].astype(object)
    md["tcr_clone_size"] = md["clones_freq"]
    return md


def build(counts_rds, meta_rds, label_col, work):
    obj, skipped = bc.read_rds_tree(counts_rds, workdir=work)
    assert not skipped, skipped
    X, cells, genes = bc.dgc_to_csr(obj)
    md = bc.read_rds_dataframe(meta_rds, workdir=work)
    assert set(md.index) == set(cells), "metadata and count barcodes differ"
    md = md.loc[cells]
    var, n_dup = bc.unique_var_names(genes)
    a = ad.AnnData(X=X, obs=bc.clean_obs(standardise(md, label_col)), var=pd.DataFrame(index=var))
    return a, n_dup


def main():
    args = bc.cli(__doc__)
    raw = Path(args.raw) / ACC
    work = Path(args.work or raw)
    out = Path(args.out) / ACC
    paths = {k: bc.download(f"{BASE}/{k}", raw / Path(k).name, md5) for k, md5 in FILES.items()}
    src = {Path(k).name: {"url": f"{BASE}/{k}", "md5": m} for k, m in FILES.items()}

    ts, nd1 = build(paths["suppl/GSE286827_countdata_TumorSpecific_CD8T.rds.gz"],
                    paths["suppl/GSE286827_metadata_TumorSpecific_CD8T.rds.gz"], "tpex_subcluster", work)
    rep = {"dataset": ACC, "subset": "TumorSpecific_CD8T", "paper_doi": DOI, "pmid": "41045934",
           "sources": {k: v for k, v in src.items() if "TumorSpecific" in k},
           "label_column": "tpex_subcluster", "duplicate_gene_symbols_renamed": nd1,
           "label_definition": ("CD8 T cells sharing a TCR clonotype (scRepertoire CTstrict) with any "
                                "CXCL13+ Tex cell, re-clustered with Seurat; clusters named by the authors"),
           "role": "validation (held out; never for development)"}
    bc.write_outputs(ts, out, f"{ACC}_TumorSpecific_CD8T", rep, ["tpex_subcluster"])

    al, nd2 = build(paths["suppl/GSE286827_countdata_CD8T.rds.gz"],
                    paths["suppl/GSE286827_metadata_CD8T_TCR.rds.gz"], "cd8t_subcluster", work)
    al.obs["in_tumor_specific_subset"] = al.obs_names.isin(ts.obs_names)
    al.obs["tpex_subcluster"] = pd.Categorical(ts.obs["tpex_subcluster"].reindex(al.obs_names).astype(object))
    rep2 = {"dataset": ACC, "subset": "CD8T_all", "paper_doi": DOI, "pmid": "41045934",
            "sources": {k: v for k, v in src.items() if "TumorSpecific" not in k},
            "label_column": "cd8t_subcluster", "duplicate_gene_symbols_renamed": nd2,
            "n_in_tumor_specific_subset": int(al.obs["in_tumor_specific_subset"].sum()),
            "crosstab_cd8t_by_tpex": pd.crosstab(al.obs["cd8t_subcluster"].astype(str),
                                                 al.obs["tpex_subcluster"].astype(object).fillna("not_tumor_specific")
                                                 ).to_dict(),
            "role": "validation (held out; never for development)"}
    bc.write_outputs(al, out, f"{ACC}_CD8T_all", rep2, ["cd8t_subcluster"])


if __name__ == "__main__":
    main()
