# Autonomous Agentic Discovery of T Cell Exhaustion Programs Across Human Cancers

A self-contained, model-agnostic multi-agent research campaign, prepared for the MIT x Google hackathon on
agentic AI for scientific discovery (7 Dec 2026, run with Google Antigravity). Everything here uses published,
openly available data.

**The question.** Januszyk et al. (*Nature* 2026) built a 15.4-million-cell pan-cancer tumour-microenvironment atlas
but resolve CD8+ T cells into only three states (GZMB+, GZMK+, ISG15+). Can a multi-agent system (1) reproduce that
annotation, (2) find - by a pre-registered, held-out benchmark - a representation that separates progenitor-exhausted
(Tpex) from terminally exhausted (Tex) and from conventional memory/effector cells, and (3) use it to find exhaustion
biology the coarse atlas hides?

| stage | agents do | gate to the next stage |
|---|---|---|
| 1 Reproduce | Januszyk Fig. 2h / 3a-c / Supp. Tables 6, 8; Zheng 2021 CD8 states; ProjecTILs; why only three CD8 states | >= 6 accepted incl. s1-01, s1-03, s1-05, and a filed report |
| 2 Benchmark | competing method agents (integration, reference mapping, gene programs, trajectories, ML, foundation models, open) scored by a frozen scorer on held-out data | >= 4 accepted method results with frozen scores, and a filed report |
| 3 Discover | TF and receptor programme discovery modelled on Chung et al. 2026: TF activity inference, state-selective TF calling, TF-TF networks, TF -> receptor map, gene programs, cross-cancer and donor replication, a Perturb-seq-ready shortlist -- in independent branches, against the pre-registered criteria in `benchmarks/STAGE3_PREREG.md` | a filed discovery report per branch, then a report tournament |

## The four foundational papers
| paper | role |
|---|---|
| Januszyk et al. 2026, *Nature*, doi:10.1038/s41586-026-11270-4 | primary dataset and Stage 1 reproduction target |
| Yoon et al. 2026, Autonomous AI agents discover reverse transcriptases with tandem repeat arrays (bioRxiv doi:10.64898/2026.10.05.755809) | multi-agent discovery architecture (worker / supervisor / curator / editor, agent-generated follow-ups) |
| Chung et al. 2026, *Nature* 651:1077, doi:10.1038/s41586-025-09989-7 (CC BY 4.0) | the model for Stage 3: Taiji TF-activity atlas, TEXterm-vs-TRM contrast, in vivo Perturb-seq validation |
| Masopust et al. 2026, *Nat Rev Immunol* 26:298-313, doi:10.1038/s41577-025-01238-2 | T cell nomenclature: subset definitions v1.0 and the Box 2 rule that every named population be defined in the methods |

Digests of Chung and Masopust are in `docs/literature/`; the four-vocabulary mapping is
**`docs/nomenclature.md`**, which is the file to read before naming anything. Digests of the earlier
supporting papers (Zheng et al. 2021 *Science* doi:10.1126/science.abe6474; Andreatta et al. 2021
*Nat Commun* doi:10.1038/s41467-021-23324-4, ProjecTILs; Mullan et al. 2023 *Front Immunol*
doi:10.3389/fimmu.2023.1306169) and 176 reproduction targets with gold values stay in `literature/`;
those three are benchmark and method sources rather than foundations. No PDFs are redistributed.

## Repository layout
| path | contents |
|---|---|
| `AGENTS.md` | the shared instructions every agent reads first |
| `campaign/` | research brief, `campaign.toml` (stages, gates, concurrency), 25 task cards, hooks, the published state vocabulary |
| `docs/` | `nomenclature.md` (the four-vocabulary map), `RUNBOOK.md`, `SWARM_PROMPT.md`, `literature/` digests of Chung and Masopust |
| `reference/` | `chung_tf_reference.csv`: 309 Chung TFs with human orthologs, the Stage 3 ground truth |
| `harness/` | model-agnostic campaign engine: file-based task queue + CLI, role prompts, schemas, selftest (49/49) |
| `literature/` | digests of Januszyk, Yoon, Zheng, Andreatta and Mullan, reproduction targets, literature manifest |
| `data/` | data manifest with md5s, fetch/build scripts for every tier, the frozen dev/validation split |
| `environment/` | pinned Python and R environments |
| `reproduction/` | the authors' enrichment script and its pre-hackathon reproduction (all 33 lymphoid rows match) |
| `benchmarks/` | frozen Stage 2 scorer, evaluation-set builder, label maps, baselines, calibration record, and `STAGE3_PREREG.md` (the Stage 3 pre-registration) |
| `methods/`, `knowledge_base/`, `discovery/`, `results/` | written from campaign state after the run |

## Launch (see `docs/RUNBOOK.md` for the day-of plan)
```bash
git clone https://github.com/BigKahuna26/tcell-exhaustion-campaign && cd tcell-exhaustion-campaign
mamba env create -f environment/python.yml && conda activate tcell-campaign
export TCELL_DATA=/path/to/tcell-exhaustion-data        # built by data/scripts (data/README.md)
export CAMPAIGN_STATE=/path/outside/the/repo/campaign-state
python harness/selftest.py && python campaign/check_box2_gate.py && python data/scripts/check_manifest.py --fast
python harness/cli.py init --campaign-dir campaign
```
Then give the orchestrator agent `harness/roles/orchestrator.md` (in Antigravity: paste `docs/SWARM_PROMPT.md` into
`/swarm`). Any agent framework that can run shell commands can participate; Antigravity is not required.

## What success looks like
| level | deliverable |
|---|---|
| minimum | the published T cell analysis reproduces and the multi-agent campaign runs end to end |
| strong | an independently benchmarked representation beats the published labels and a marker-score baseline on held-out data |
| exceptional | previously unreported exhaustion biology, validated in held-out studies/cohorts and checked against the literature |

## Data and licences
Januszyk atlas: Zenodo 10.5281/zenodo.23029384 (CC0). Benchmarks: GEO GSE156728, GSE286827, GSE179994, GSE266919;
ProjecTILs reference maps (figshare). See `benchmarks/benchmark_manifest.csv`. `reference/chung_tf_reference.csv`
is derived from Chung et al. 2026 Supplementary Tables 2-5 (CC BY 4.0) and contains no benchmark answers.
Masopust et al. 2026 is **not** open access (Springer Nature holds exclusive rights; no Creative Commons
statement in the PDF), so it is cited and digested here but never redistributed. Code in this repository: MIT.
