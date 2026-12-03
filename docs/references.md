# References

What each paper is actually used for in this campaign, not just a citation list. A
paper's role here is deliberate: being an anchor does not make it a scoring target.

## The four anchors

**Januszyk et al. 2026 — "Conservation of the tumour microenvironment across organs
and species."** *Nature*, doi `10.1038/s41586-026-11270-4`.
**Role: the data. This is the subject of the campaign.** 12,855,771 human cells from
190 public datasets across 42 cancers; 1,582,907 lymphoid cells in 11 subpopulations,
of which three are CD8 states — `CD8_GZMB`, `CD8_GZMK`, `CD8_ISG15`. Atlas on Zenodo,
doi `10.5281/zenodo.23029384` (CC0); code at `michaeljanuszyk/scTME`. Stage 1
reconstructs this annotation; Stages 2 and 3 work on these cells. Note the published
CD8 labels contain no progenitor-exhausted and no tissue-resident class.

**Yoon et al. — "Autonomous AI agents discover reverse transcriptases with tandem
repeat arrays."** *bioRxiv*, doi `10.64898/2026.10.05.755809`.
**Role: the precedent for the campaign form, not the science.** The reference point
for what an autonomous multi-agent discovery campaign looks like end to end:
119 tasks, 949 sessions, 98 agent-generated follow-ups, 215.6M tokens, 21.5 h,
19 reports. Used to calibrate campaign structure and reporting, not methods.

**Chung et al. 2026 — "Atlas-guided discovery of transcription factors for T cell
programming."** *Nature* 651:1077, doi `10.1038/s41586-025-09989-7` (CC BY 4.0).
**Role: related work and methodological starting point. NOT a scoring target.**
Their Taiji pipeline ranks TFs by personalised PageRank over a regulatory network
built from motif affinity, chromatin accessibility and expression, validated with
in vivo Perturb-seq. Two things to be clear about:
- Taiji **cannot run on Januszyk**, which is scRNA-only with no accessibility layer,
  and four of Chung's six paired human datasets sit under `EGAS00001006141` at EGA
  (controlled access, DAC approval required). What transfers is the statistical
  scaffold, which operates on a TF x sample activity matrix however it was obtained.
- Their mouse TF tables (`reference/chung_tf_reference.csv`) are a **verification
  check** that our implementation is wired correctly — recovering a reasonable share
  of them means nothing is inverted. They are **not** the Stage 3 score. Grading
  discovery in human tumours by agreement with a mouse LCMV result would be
  reproduction wearing discovery's clothes. Stage 3 criteria are Januszyk-internal.

**Masopust et al. 2026 — "Guidelines for T cell nomenclature."**
**Role: the naming standard every state name in this repo follows.** Its subset
definitions v1.0 and Table 5 exhaustion subsets (progenitor/precursor, intermediate/
effector-like, terminally differentiated) are mapped to our vocabulary in
`docs/nomenclature.md`. Its Box 2 — authors should define their cell names in the
methods — is enforced programmatically by the gate in `campaign/hooks.py`.
*Licence not verified; no PDF is committed to this repo.*

## Functional reference data

**Baxter et al. 2023.** *Immunity* 56:1320–1340, doi `10.1016/j.immuni.2023.05.008`
(Wherry lab). **Role: the functional ground truth for the chromatin layer.** An in
vivo CRISPR screen of 226 epigenetic regulators in LCMV Armstrong and Clone 13 at
days 8 and 15, in `reference/baxter_epi_reference.csv` (223 mapped, 220 unique human
symbols). Its conclusion — PBAF rather than BAF drives the exhaustion-associated
chromatin transition — falls out of the raw Z-scores: ARID2, PBRM1 and BRD7 are all
chronic-selective, ARID2 at rank 1 of 226. **PBAF is a positive control for the
method, not a target for agents to rediscover.** Distinct from Chung in kind: this is
perturbation data, so it reports what a gene *does*, not what it correlates with.

## Benchmark and evaluation data

Label agreement with these is an **optional comparison** used to interpret a
disagreement or judge novelty — never a requirement. A method that reproducibly
separates a population one of these papers merged should get credit for that, not be
marked down for disagreeing.

**Zheng et al. 2021 — pan-cancer single-cell landscape of tumour-infiltrating T
cells.** *Science*. GEO `GSE156728`. The development/validation backbone: split by
cancer type (development BC, OV, RC, UCEC, THCA, FTC; validation BCL, ESCA, MM, PACA
plus CHOL Smart-seq2), 0 donors and 0 cancer types shared. Its 17 CD8 clusters,
including `CD8.c14.Tex.TCF7`, are the substrate for the split-versus-continuum
question.

**Cha et al. 2025.** *Cell Reports Medicine*, doi `10.1016/j.xcrm.2025.102408`. GEO
`GSE286827`. HNSCC, neoadjuvant durvalumab ± tremelimumab. Supplies held-out
Tpex1/Tpex2/Tex labels inside a TCR-gated tumour-reactive subset — validation only,
never used to fit a threshold.

**Zhang et al. 2025.** *Cancer Cell*. GEO `GSE266919`. TNBC, 43 donors. Supplies the
conventional-memory negatives for the memory-dilution stress test.

**Liu et al. 2022.** GEO `GSE179994`. **Development, not validation** — 5 of its 36
donors contribute 2,474 cells to the ProjecTILs human CD8 reference, so validating on
it would score a reference-trained method on part of its own training data.

**Andreatta & Carmona 2021 — ProjecTILs.** *Nature Communications*. Reference-based
projection, staged as a development-side reference. **Leakage caveat, load-bearing:**
the human **CD4** TIL map is built from Zheng 2021 data and is deliberately **not
staged** — using it would leak into the Zheng validation split. The human CD8
reference contains GSE179994 cells, which is why that dataset is development.

## Method dependencies

**Aibar et al. 2017 (SCENIC)**, *Nature Methods*; **Van de Sande et al. 2020
(pySCENIC protocol)**, *Nature Protocols*. The RNA-only regulon baseline. Known
limitation, measured here: motif-pruned regulons are structurally blind to chromatin
remodellers — only 50 of the 220 screened epigenetic regulators are in the SCENIC TF
universe, 10 obtained a regulon, and none of the 8 chronic-selective hits did.

**Müller-Dott et al. 2023 (CollecTRI)**, *Nucleic Acids Research*; **decoupler**
(Badia-i-Mompel et al. 2022, *Bioinformatics Advances*). Prior-based TF activity, used
as an orthogonal route to SCENIC and as a weak positive control for TF->receptor edges.

**Türei et al. 2016 (OmniPath)**, *Nature Methods*. Interaction layers with per-edge
provenance — `sources`, `references`, `curation_effort` — which is what allows an edge
to be labelled by evidence type (physical binding, shared complex, phosphorylation,
TF-target) rather than collapsed into one score, and what makes the study-bias control
measurable.

**Leiden** (Traag et al. 2019, *Scientific Reports*); **GRNBoost2 / arboreto**
(Moerman et al. 2019, *Bioinformatics*); **cNMF** (Kotliar et al. 2019, *eLife*).

---
**Provenance of these citations.** The four anchors and Baxter were read from the
deposited PDFs in this project, and their DOIs, journal and page numbers were taken
from those records. The GEO and Zenodo accessions were verified against the staged
data. **The method-dependency citations in the last section were written from general
knowledge and were not verified against the publications in this session** — check the
year, journal and author list before quoting them anywhere that matters. Where a
licence is not stated it was not verified, and no publisher PDF is committed here.
