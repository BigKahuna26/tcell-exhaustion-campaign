# Day-of runbook: MIT x Google agentic-science hackathon, Mon 7 Dec 2026 (Google Cambridge)

The machinery is built before the day; on the day the agents do the science. The person running the
campaign (the "operator") does not analyse data: they start agents, watch `status`, run gates, and keep the
schedule. Everything below is a command or a decision with a time attached.

## 0. Before the day
| when | what | done when |
|---|---|---|
| by Nov 30 | sign-up form: project name "Autonomous Agentic Discovery of T Cell Exhaustion Programs Across Human Cancers", PI, participant, MIT email, **gmail (required for Antigravity)** | form submitted |
| when setup instructions arrive | install Antigravity, sign in with that gmail, open this repository | an agent answers in the repo |
| same day | **compatibility checks** (section 1); fix or plan around every failure | all four pass, or fallbacks chosen |
| Dec 4-6 | fresh clone; `mamba env create -f environment/python.yml`; `mamba env create -f environment/r.yml && conda activate tcell-campaign-r && Rscript environment/install_r_packages.R` (about 30 min; must end with a status table and no MISSING); `python harness/selftest.py` (52/52); `python campaign/check_box2_gate.py` (14/14); `python campaign/gates/test_stage3_gate.py` (27/27); `python benchmarks/test_interaction_layers.py` (4/4); `python data/scripts/check_manifest.py --fast`; rehearse a short campaign on the small tier with a throw-away `CAMPAIGN_STATE` | all green; rehearsal state deleted |
| Dec 6 | the operator edits `campaign/brief.md` Part 1 and removes its DRAFT header (agents judge against it); commit | brief final |
| evening before | laptop charged; data folder (`$TCELL_DATA`, about 17 GB) on the internal disk with >= 50 GB free; PDFs in `$TCELL_DATA/literature/` | packed |

## 1. Compatibility checks (must pass before relying on /swarm)
## Reserve for discovery — the capacity rule

The failure to avoid is spending the day on reproduction. The campaign this rule comes from had
Stage 1 already passed with 35 follow-ups still queued and 111 of 160 task slots allocated; the
regulatory work those follow-ups existed to support never started.

- **27 seeded tasks, `max_followups = 60` per branch.** Treat **20 of that 60 as reserved for
  Stage 3.** If Stages 1 and 2 have consumed 40 releases, triage stops releasing into them and
  defers with `release_to_stage`, whatever the proposal's merit.
- **Start Stage 2 and Stage 3 work as soon as their prerequisites pass**, not when the queue is
  empty. A stage gate is held only by seeded tasks and by follow-ups triage marked
  `blocking: true` (work that could *invalidate* a downstream result). Optional refinements are
  backlog and appear in the gate record under `backlog_not_blocking` — visible, still runnable,
  not stalling anything.
- **Reserve the last block of the day for one complete cycle.** The Dec 7 target is ONE inspectable
  worker -> supervisor -> revision -> export cycle ending in a regulatory hypothesis, not breadth.
  `min_advancing_candidates = 1` encodes that. If at 14:15 no Stage 3 candidate has cleared, stop
  releasing follow-ups entirely and drive the single most advanced comparison through to
  `hypotheses.csv`.
- A half-finished cycle exports nothing. Two finished reproduction follow-ups and no hypothesis is
  a worse day than one hypothesis and a visible backlog.

## Antigravity — confirmed setup (2026-12-03)

Access is provisioned and the **Science plugin bundle is enabled** (Customizations → Science →
Add): literature connectors (OpenAlex, PubMed, arXiv, bioRxiv, ClinicalTrials.gov, openFDA),
genomics (Ensembl, GTEx, Open Targets, ClinVar, gnomAD) and structure tools (AlphaFold DB, PDB,
UniProt, Mol* viewer). Sign in with the provisioned Google account directly — **not** via
"Use Business Account" → "Continue with Google Cloud", which does not carry the upgraded quota.

**What the plugin bundle does and does not cover.** It covers literature and public-database
lookups, which is most of what a worker needs for interpretation and provenance. It does **not**
provide the analysis stack: scanpy, pySCENIC, decoupler, anndata and the rest live in local conda
environments, and every heavy step runs through them. Agents reach them by absolute interpreter
path, which works regardless of whether `conda activate` is available inside the app:

```
PY_MAIN=/Users/trentoncampos/.claude-science/conda/envs/tcell-campaign/bin/python
PY_SCENIC=/Users/trentoncampos/.claude-science/conda/envs/scenic/bin/python
```

`tcell-campaign` carries scanpy 1.11.5, decoupler 2.2.0, gseapy, cnmf, scvi, harmonypy, pydeseq2
and scikit-learn; `scenic` carries pyscenic 0.12.1 with its pinned numpy 1.26.4 and ctxcore. The
two are deliberately separate — pySCENIC's pins are incompatible with the main stack.

**Exports that go at the top of every launch prompt**, since an agent in a fresh terminal inherits
nothing:

```
export TCELL_DATA=/Users/trentoncampos/Documents/tcell-exhaustion-data
export CAMPAIGN_REPO=<absolute path to the clone>
export CAMPAIGN_STATE=~/campaign-state-dec7          # new folder, outside every worktree
```

`TCELL_DATA` now matters for more than data loading: `resolve_reference()` uses it to find the
large reference tables that are staged rather than committed (`reference/interactions_human.csv`,
66 MB, and `reference/protein_study_bias.csv`). Without the export, a worker on card `s3-03` gets a
`FileNotFoundError` naming every location tried.

**Three environment traps agents will hit**, all measured on this machine and all with a worked
alternative in the repo:

1. `sc.pp.neighbors` raises `'csr_array' object has no attribute 'getnnz'` (scanpy/scipy sparse
   container mismatch), which also breaks `sc.tl.diffmap` and anything else built on the neighbour
   graph. Use `campaign/exchange/exchange_common.diffusion_components()`.
2. `dask.distributed` cannot bind sockets in a sandbox, so `arboreto.algo.grnboost2` and
   `prune2df`'s default backend fail. Use `grnboost_local.py` and
   `client_or_address="custom_multiprocessing"`.
3. `df2regulons` stalls beyond 35 minutes; build regulons from the pruned `(TF, MotifID)` table
   instead, and pickle `prune2df` output rather than writing parquet.

1. **Shell + environment.** An Antigravity agent runs `python harness/selftest.py` in a terminal and reports
   `52/52`. If `conda activate` is unavailable to agents, give every agent
   `TCELL_PY=<abs path>/envs/tcell-campaign/bin/python` and the instruction to use `$TCELL_PY` for `python`.
2. **Shared state across worktrees.** /swarm gives each worker its own git worktree. Two agents in different
   worktrees each run `python harness/cli.py status` against the same absolute `CAMPAIGN_STATE`, and both see a
   claim made by the other. `CAMPAIGN_STATE` and `TCELL_DATA` must be absolute paths outside every worktree,
   readable and writable by every agent.
3. **Environment variables reach sub-agents.** A worker started by the coordinator prints `$CAMPAIGN_STATE`,
   `$TCELL_DATA` and `$CAMPAIGN_REPO`. If not, the exports go at the top of every launch prompt
   (`docs/SWARM_PROMPT.md` already does this).
4. **Real concurrency.** Start 4 trivial agents at once; note how many run truly in parallel and whether the
   quota meter moves. That number, not the invitation, sets the staffing levels in section 2.

## 2. Capacity: caps are ceilings, staff below them
`campaign.toml [config.concurrency]` is frozen into the state at `init` (worker 10, supervisor 5, validator 3,
novelty 3, judge 6, one each of curator, editor, triage). The orchestrator staffs **at most** that many and
fewer when the machine or the quota says so.

Memory per job, estimated from the tiers' non-zero counts (float32 values + int32 indices, about 8 bytes per
non-zero; working copies come on top):

| input | cells | in-memory X | jobs at once on 64 GB |
|---|---|---|---|
| small tier | 23,837 | < 0.5 GB | many |
| CD8 intermediate | 487,368 | about 5 GB | 6-8 |
| lymphoid full | 1,582,907 | about 16 GB | 2 |
| TME non-lymphoid | 1,533,419 | about 26 GB | 1, alone |
| benchmark eval sets | 300-43,192 each | < 1 GB | many |

On a 64 GB laptop with no GPU: 8 workers on small/intermediate tiers, or 2 on the full lymphoid tier, never
both. scVI and foundation models run on CPU only; s2-06 must subsample. If a larger machine is offered on the
day, give it the full-tier tasks.

## 2b. The three-stage flow and what each stage is scored against

| stage | what agents do | scored against | gate |
|---|---|---|---|
| **1 Reproduce** | reproduce published numbers from Januszyk 2026 (and Zheng 2021, ProjecTILs) | `literature/reproduction_targets.csv` gold values, 10% / 0.5% tolerance | >= 6 accepted incl. s1-01, s1-03, s1-05, 1 filed report |
| **2 Benchmark** | seven competing annotation methods (s2-01..s2-07) | the **frozen** scorer `benchmarks/score.py`, seven criteria, sealed validation labels; baselines in `benchmarks/baselines.csv` | >= 4 accepted method results, each carrying a `score.json` from the frozen scorer, 1 filed report |
| **3 Discover** | regulatory discovery on comparisons the analyst chooses (s3-01..s3-08) | the **pre-registered** criteria in `benchmarks/STAGE3_PREREG.md`: advancement on the Januszyk-internal **J1-J5**, scored by `benchmarks/score3_januszyk.py` against `benchmarks/stage3_thresholds.csv` | 1 filed discovery report per branch, then the judge tournament |

Stage 3 **does** have an automatic scorer — `benchmarks/score3_januszyk.py`, enforced by
`campaign/gates/stage3_gate.py` (27 regression cases). Advancement is decided on J1-J5, which are
internal to Januszyk; **no result has to reproduce any external reference list to advance.** The
Chung C1/C3 comparison survives as optional, non-gating calibration and is NOT APPLICABLE wherever
the chosen comparison has no TEXterm-like and TRM-like pair, which is every Januszyk comparison by
default. `benchmarks/score3.py` is retained as a wiring check only, reached solely inside
`chung_diagnostic()`.

The analyst chooses the comparison; there is no fixed axis. The eight cards are a dependency chain,
not a menu, and the chain is now **enforced** through `source_task_ids` in each card's frontmatter
(`s3-02`-`s3-05` and `s3-08` consume `s3-01`; `s3-06` consumes `s3-02`-`s3-05`; `s3-07` consumes
`s3-06`). Until `s3-01` is accepted, `sources_settled()` refuses every other Stage 3 claim —
previously all eight were claimable in parallel and workers would have started before `A` and `W`
existed:

1. **s3-01 TF activity inference** builds the TF x sample activity matrix `A` and the TF -> target matrix `W`,
   plus the >= 100-permutation null that criterion C2 needs, plus the list of ground-truth TFs that gene
   filtering removed before inference. Everything else on the branch consumes these.
2. **s3-02 state-selective TF calling** is scored on C1 (recall of Chung's 34 TEXterm single-taskers; Chung's
   own human numbers are 19/34 by activity and 24/34 by expression), C2 and C3 (TEXterm-vs-TRM AUROC).
3. **s3-03 TF-TF networks** and **s3-04 TF -> receptor map** extend it; C6 (the receptor layer) is deliberately
   unimplemented in the reference baseline, so there is nothing to copy.
4. **s3-05 gene programs** proposes candidates, **s3-06** subjects every candidate to C4 (leave-one-tumour-type-out)
   and C5 (donor bootstrap), and **s3-07** turns the survivors into a <= 19-TF Perturb-seq shortlist (C7).
5. **s3-90** files the branch report.

Three things the operator should expect to see in every Stage 3 report, because the cards demand them: the
Stage 2 score of the labelling the branch used (Stage 3 numbers are conditional on it), the C2 permutation
null beside every real number, and a statement that C1's ceiling is 33/34 rather than 34/34 because ZSCAN20
has no known binding motif. A branch that reports a bare recall with no null has not done the task.

Agents may not invent a cell-population name without defining it (AGENTS.md rule 9, `docs/nomenclature.md`).
If `submit` starts returning `Box 2:` problems, that is the gate working, not an infrastructure failure.

## 3. Timeline
| clock | phase | operator actions | exit criterion / fallback |
|---|---|---|---|
| 09:00-09:30 | check-in | boot; export `TCELL_DATA`, `CAMPAIGN_STATE` (a new folder, e.g. `~/campaign-state-dec7`) and `CAMPAIGN_REPO`; `python harness/selftest.py`; `python data/scripts/check_manifest.py --fast`; `python harness/cli.py init --campaign-dir campaign`; `caffeinate -dims &` | `status` shows 27 tasks, open stage 1 |
| 09:30-10:00 | opening remarks | ask the Google team: model, per-user quota, max parallel agents, whether /swarm is enabled; set staffing | staffing numbers written down |
| 10:00 | **launch Stage 1** | paste `docs/SWARM_PROMPT.md` into /swarm; the coordinator staffs workers on s1-01...s1-08 and supervisors as results land; s1-90 waits for its sources automatically | first submissions within about 25 min (dry run: 21 min for s1-01) |
| 10:00-11:30 | Stage 1 runs | check `status` every 10 min; act only on infrastructure problems | `gate --stage 1` passes (6 accepted incl. s1-01, s1-03, s1-05). If not by 11:45, read the gate's `problems`. Every released Stage 1 follow-up holds the gate, so triage releases only follow-ups that change a Stage 2 decision |
| about 11:30-13:30 | **Stage 2** | the seven method agents (s2-01...s2-07) in parallel; the frozen scorer runs at each submit (about 1 min); validators re-test adopted methods | `gate --stage 2` (4 accepted, every accepted method scored) |
| 12:30-13:30 | lunch | the campaign keeps running: laptop on power, lid open, `caffeinate`; check `status` once | none |
| 13:30 | **Stage 3** | after the Stage 2 gate: `cli.py fork --name d2 --from-stage 3` (and `d3` if quota allows); staff each branch with its own agents (`--branch d2`) | if Stage 2 is not through by 13:45: present minimum success (section 5) and run Stage 3 in `main` only on s3-01, s3-02 and s3-07 (activity, state-selective TFs, shortlist) |
| 14:15 | stop new work | stop dispatching workers; let review, validation, novelty, curation and editing finish | every branch has >= 1 filed report or a stated reason |
| 14:30 | freeze | `cli.py tournament make --branches main,d2,d3`; staff judges; `cli.py tournament rank`; `cli.py export` | `results/`, `methods/`, `knowledge_base/`, `discovery/` written |
| 14:30-15:00 | build the report-out | fill the template in section 6 from the exported files only | 4 slides |
| 15:00-15:45 | report-outs (3-5 min) | present | |
| after | publish | commit the exported folders on a `results-dec7` branch (no PDFs, no private paths); push | |

## 4. What to watch
- `python harness/cli.py status [--branch b]`: task states per stage, live claims per role, pending proposals,
  and `waiting_on_sources` (report tasks held until their sources are terminal: expected, not stuck).
- `tail -f $CAMPAIGN_STATE/tcell-exhaustion-v1/main/events.jsonl`: claims, submits, rejected submits, gates.
- Red flags: the same rejection three times in a row (infrastructure: stop that role and fix the cause);
  `lease_expired` events (an agent died or forgot `heartbeat`; the task returns to the queue by itself);
  a growing proposal queue (staff the triage agent).
- Never edit state by hand and never "fix" a failed gate; the gate's `problems` list says what is missing.

## 5. Success tiers and where the evidence is
| tier | shown by |
|---|---|
| minimum: published T cell analysis reproduced, campaign runs end to end | accepted Stage 1 tasks and s1-90 in `results/tasks.csv`; `results/campaign_statistics.md` |
| strong: a better, independently benchmarked representation of exhaustion states | `methods/leaderboard.csv`: a method above every baseline (composite > 0.380, worst held-out macro-F1 > 0.312, and in pools A and B memory->Tpex <= 0.25 and Tpex recall minus memory->Tpex >= 0.10, which no baseline meets) with validator CONFIRMED |
| exceptional: previously unreported biology, independently supported | a filed Stage 3 report in `discovery/` whose candidates pass C2, C4 and C5 of `benchmarks/STAGE3_PREREG.md` and are **not** in `reference/chung_tf_reference.csv`, with validator CONFIRMED on held-out studies, novelty NOVEL or PARTIALLY_KNOWN with resolvable citations, and its tournament rank |

## 6. Report-out template (3-5 minutes, 4 slides)
1. **Question and set-up.** Can autonomous agents find exhaustion programs that a 15.4M-cell atlas's three CD8
   labels miss? Four papers; harness roles (worker, supervisor, statistical validator, novelty checker,
   curator, editor); a frozen seven-criterion benchmark with development and validation data kept apart.
2. **Reproduction.** The s1-90 table: target, published, reproduced, within tolerance. One sentence on the
   limits of the published annotation (no Tpex state) with the numbers from s1-05.
3. **Benchmark.** `methods/leaderboard.csv` against the three baselines (prior-random floor 0.029,
   Januszyk-label transfer 0.269, marker score 0.380; none separates Tpex from memory). Which methods were adopted, which the validator refuted.
4. **Discovery and the campaign.** Top-ranked filed reports with their validator and novelty verdicts; the C1 recall against Chung's 34 TEXterm single-taskers next to Chung's own 19/34 and 24/34, with its permutation null;
   `results/campaign_statistics.md` beside Yoon et al. (119 tasks, 949 sessions, 98 agent-generated follow-ups,
   21.5 h, 19 reports). Next steps.

## 7. Fallbacks
| failure | do this |
|---|---|
| /swarm unavailable or cannot run shells | open agent conversations by hand, one per role, each with its prompt from `docs/SWARM_PROMPT.md` section 3 |
| quota exhausted | stop dispatching; finish reviews already claimed; `cli.py export`; present what passed |
| laptop out of memory | at most 1 worker on a full tier; the rest use the intermediate or small tier |
| a frozen file was edited by accident | `git checkout -- <file>`; scores computed while it differed are void (the hook refuses them) |
| an environment breaks | stop that role after three identical failures; rebuild from `environment/*.yml` in a second terminal |
