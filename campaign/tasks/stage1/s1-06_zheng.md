+++
id = "s1-06"
stage = 1
kind = "analysis"
title = "Reproduce Zheng et al. 2021 CD8 meta-cluster composition from GSE156728"
+++
Using the staged Zheng 2021 benchmark object (`$TCELL_DATA/benchmarks/GSE156728/`; see
`benchmarks/benchmark_manifest.csv` for which cancer types are development vs validation), reproduce
the CD8 meta-cluster composition per cancer type and the prevalence of the terminal Tex cluster(s)
reported in Zheng et al. 2021 (gold values in `literature/reproduction_targets.csv`; methods in
`literature/digests/digest_zheng2021.md`). Reproduce the marker profile of the Tex and the
Tpex-like/precursor clusters with author labels. Use only what the public deposit supports and say
what it does not (e.g. TCR-based transition paths if clonotypes are absent). Verdict REPRODUCTION.
