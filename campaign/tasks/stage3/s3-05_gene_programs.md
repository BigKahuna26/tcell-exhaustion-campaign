+++
id = "s3-05"
stage = 3
kind = "analysis"
title = "Gene programs across CD8 subsets: what the regulons do, beyond the TFs that drive them"
[flags]
source_task_ids = ["s3-01"]
requires_validation = true
requires_novelty = true
+++
Move from TFs to the programs they run. Define gene programs over the canonical states - from regulon target sets, from unsupervised factorisation, or from both - and characterise which programs are shared across states and which are state-restricted. Chung's analogue is the TF-wave analysis (PCA on normalised PageRank, first 10 PCs covering >70% of variance, k-means, Silhouette over five distance metrics selecting Pearson correlation, seven dynamic patterns) plus the per-community pathway enrichment.

**Pre-registered criteria: C2, and C4 and C5 as reported by s3-06** (`benchmarks/STAGE3_PREREG.md` section 5). Every program must come with its label-permutation null; a program whose permuted version scores the same is a property of the gene set's size and expression level, not of the states. Programs that will go forward to s3-06 for leave-one-tumour-type-out and donor bootstrap must be defined now and not redefined after seeing those results.

Two specific things to look for, both of which the frozen vocabulary hides and neither of which is guaranteed to be there. First, `isg` and `proliferating` are programs, not lineages - a cycling progenitor-exhausted cell and a cycling terminally exhausted cell are both `proliferating` and lose their lineage position (`docs/nomenclature.md` section 4.3). Recovering the lineage underneath an orthogonal program is a legitimate program-level result. Second, `tex` is a lump: a program that splits it along the intermediate-to-terminal axis is interesting, is not what the benchmark asked for, and introduces a new population name, so it must carry a marker-level definition under the Box 2 rule.

**What counts as a discovery** (pre-registration section 6): a program or TF that passes C2, C4 and C5 and is **not** in `reference/chung_tf_reference.csv`. Recovery of Chung's list validates the method; the ranked residual is the output. Say explicitly what this adds beyond Zheng et al. 2021 and beyond Chung's mouse catalogue.

Use the state representation the Stage 2 gate adopted (knowledge base and the filed Stage 2 report); if none was adopted, use the marker-score baseline and say so. Stage 3 scores are conditional on the labelling used: report the Stage 2 score of that labelling next to your result (`benchmarks/STAGE3_PREREG.md` section 7). Develop on DEVELOPMENT data only (Januszyk `split == "development"`, benchmark rows with role `development`). Ground truth is `$CAMPAIGN_REPO/reference/chung_tf_reference.csv`: join on the `tf_human` column, never on an uppercased mouse symbol (13% of the mapping breaks, e.g. Zfp523 -> ZNF76). State names follow `$CAMPAIGN_REPO/docs/nomenclature.md`; a population name that is not in `campaign/state_vocabulary.csv` needs a marker-level definition in `analyst_supplied` or submit refuses the payload. Verdict DISCOVERY.
