# Januszyk et al. 2026 - pre-hackathon reproduction

`subpopulationEnrichment.R` is the authors' script (scTME repository, `code/code_to_analyze_atlas/`). Run unchanged
on the deposited per-cell metadata (Zenodo 10.5281/zenodo.23029384; 12,855,771 cells) with R 4.4 and `weights` 1.1.2:

- `supp_table8_reproduced_from_metadata.csv` - the script's own (display-rounded) output;
- `supp_table8_full_precision.csv` - the same 120 rows unrounded (`bind_rows(results)`).

All 33 lymphoid rows (tumour vs non-malignant, stage 3/4 vs 1/2, non-responders vs responders) match the published
Supplementary Table 8 (|delta fold-enrichment| < 0.001, identical n). The paper's quoted lymphoid fold-enrichments:
CD8+ISG15+ 2.37 (text 2.4), CD8+GZMB+ 1.54 (1.5), Treg 1.81 (1.8), Tfh 1.62 (1.6); CD8+GZMB+ 0.84x in stage 3/4 vs
1/2 (text: enriched in early-stage disease).

Known discrepancy: the script floors P at 2.2e-16 after Benjamini-Hochberg; the published table floors before, so a
few BH-adjusted P values differ (published 8.07e-16 vs script 2.2e-16). The deposit has 1,582,907 lymphoid cells;
the Fig. 2h legend says 1,580,785.
