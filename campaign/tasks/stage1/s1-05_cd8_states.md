+++
id = "s1-05"
stage = 1
kind = "analysis"
title = "What the three published CD8 labels contain: Tpex, Tex, memory, effector, IFN"
[flags]
requires_validation = true
+++
On the CD8 intermediate tier (`$TCELL_DATA/januszyk2026/intermediate/januszyk_human_cd8_intermediate.h5ad`,
DEVELOPMENT studies only), characterise each published CD8 label (GZMB+, GZMK+, ISG15+) with fixed,
literature-defined panels declared in `analyst_supplied` BEFORE looking at results: progenitor
(TCF7, SLAMF6, IL7R, SELL, LEF1, XCL1, CD27, CD28), terminal (HAVCR2, ENTPD1, TOX, PDCD1, LAG3,
TIGIT, CXCL13, LAYN, GZMB, PRF1), memory (IL7R, SELL, CCR7), effector (CX3CR1, KLRG1, FGFBP2,
GZMH), tissue-resident (ZNF683, ITGAE), IFN (ISG15, IFIT1, MX1). Report per-label detection fractions
and module scores at the SAMPLE level (pseudobulk), by cancer. Positive control: terminal genes higher
in GZMB+ than GZMK+. Then state the limitations of the three-label scheme quantitatively (e.g.
what fraction of GZMK+ cells co-express progenitor vs memory programs; does GZMB+ mix terminal Tex with
cytotoxic effectors?). Transcript-level PDCD1/TOX/TCF7 detection is low in true Tpex -- report
detection rates, do not gate on them. Verdict BASELINE.
