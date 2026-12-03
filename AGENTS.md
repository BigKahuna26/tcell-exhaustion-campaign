# AGENTS.md — read this before doing anything

You are one agent in a multi-agent research campaign: **Autonomous Agentic Discovery of T Cell
Exhaustion Programs Across Human Cancers**. Many agents run at once. You coordinate ONLY through the
campaign harness CLI; you never edit campaign state by hand.

## 1. Environment
```bash
conda activate tcell-campaign            # built from environment/python.yml
export TCELL_DATA=/abs/path/to/tcell-exhaustion-data     # the staged data folder (read-only)
export CAMPAIGN_STATE=/abs/path/to/campaign-state         # shared state, OUTSIDE every git worktree
export CAMPAIGN_REPO=/abs/path/to/this/checkout           # your worktree of this repository
export NUMBA_CACHE_DIR=/tmp/numba_cache_$USER             # before importing scanpy
export MPLCONFIGDIR=/tmp/mpl_$USER                        # matplotlib font cache
```
A script that imports a sibling module (e.g. a parent task's code copied next to it) should start with
`sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))`; some shells set `PYTHONSAFEPATH`.
If `conda activate` is unavailable in your shell, use `conda run -n tcell-campaign python ...`, or the
interpreter path your launcher gave you as `$TCELL_PY`. Do not install packages into the environment.
R work (ProjecTILs, SingleR) uses the `tcell-campaign-r` environment (`environment/r.yml`).

Commands you record must re-run from your `files_dir` for a reviewer in another worktree: refer to the
repository as `$CAMPAIGN_REPO` and to data as `$TCELL_DATA`, never by a relative path such as `../repo`.
Do not inline those variables (`TCELL_DATA=/Users/... python x.py`): every agent has them exported. Scripts
take an output directory argument or write to `.`; say in your log which warnings are expected.
Do not wrap commands in `/usr/bin/time` (it exits non-zero under sandboxing even when the command succeeds);
macOS has no `timeout` command. `benchmarks/run_method.py` records wall time and memory.

## 2. Your role
Your launcher told you a role and an agent id. Read `harness/roles/<role>.md`, then loop:
```bash
python harness/cli.py next     --role <role> --agent <your-id> --branch <b>   # claim + packet (default branch main)
#   ... do the work; outputs ONLY into the packet's files_dir ...
python harness/cli.py schema   --role <role>                                  # exact JSON format (no state needed)
python harness/cli.py validate --role <role> --task <id> --file result.json   # offline pre-check
python harness/cli.py submit   --role <role> --agent <your-id> --task <id> --file result.json --branch <b>
```
until `next` returns `none`. If `submit` answers `ok: false`, fix every listed problem and resubmit.
The packet carries the campaign brief: the hit criteria, disqualifiers and controls you are judged against.
`findings[].evidence_command` must equal a `commands_run` entry exactly; record each command as you ran it.

## 3. Data (read-only; never write under $TCELL_DATA)
| tier | path under $TCELL_DATA | cells | use |
|---|---|---|---|
| small | `januszyk2026/small/januszyk_human_lymphoid_small.h5ad` | ~30k lymphoid, development studies only | debugging, prototyping |
| intermediate | `januszyk2026/intermediate/januszyk_human_cd8_intermediate.h5ad` | 487,368 CD8 T cells | method development and benchmarking |
| full | `januszyk2026/full/januszyk_human_lymphoid_full.h5ad` | 1,582,907 lymphoid | reproduction, final runs |
| full | `januszyk2026/full/januszyk_human_tme_nonlymphoid_full.h5ad` | 1,533,419 myeloid/stromal | microenvironment direction |
| mouse | `januszyk2026/mouse/januszyk_mouse_lymphoid_full.h5ad` | 332,179 mouse lymphoid | cross-species direction |
| metadata | `januszyk2026/metadata/tme_atlas_human_metadata.csv.gz` | 12,855,771 (all cells) | composition, Fig. 3 statistics |
| benchmarks | `benchmarks/<accession>/` | see `benchmarks/benchmark_manifest.csv` | labelled external cohorts |
| literature | `literature/pdfs/`, `literature/supplementary/` | — | papers, supplementary tables |

Metadata CSV: read with `pd.read_csv(path, low_memory=False)` (C engine; empty fields become NaN), or with
`pyarrow.csv` and explicit `null_values` (as s1-01's `reproduce_st8.py` does). With pandas
`engine="pyarrow"` and `dtype=str`, empty fields become the literal string "None", a silent extra category.
The CSV has no `split` column: join
`$TCELL_DATA/januszyk2026/metadata/januszyk_split_v1.csv` on **`(study, cancer)`**, never on
`study` alone.

> **Corrected 2026-12-03 — this line previously said `study`, which is wrong.** The file has
> 206 rows over 190 distinct studies, because 10 studies span more than one cancer. A study-only
> join duplicates rows (206 -> 270 on the split file itself) and makes the validation *category*
> ambiguous for four studies — GSE123813, GSE125449, GSE151530 and GSE189903 are each
> `validation_study` for one cancer and `validation_cancer` for another.
>
> **It does not cause development/validation crossover.** Measured: **0 studies span development
> and validation**, so a study-only join cannot move a validation cell into development. An
> earlier version of this note claimed it could; that claim was wrong and is withdrawn. The
> defect is duplicated rows and an ambiguous validation category, which is still enough to
> corrupt a per-split count or a held-out-cancer analysis.
>
> After merging, verify: the row count is unchanged, cell ids are unique, and no cell carries
> more than one `split`.
From Stage 2 on, filter to development BEFORE looking (`a = a[a.obs["split"] == "development"]`): a cross-tab
over the whole tier already shows validation labels. Reading an evaluation file's gene names (`var` index), e.g. to
choose a shared gene universe, is allowed; its cells and `obs` are opened only by your frozen method.

All h5ad files: `X` = raw counts (float32, CSR cells x genes). Normalise yourself and say how.
`obs` carries the published labels (`cellType_fine`), `sample`, `study`, `cancer`, `site`,
`sorting`, `clinical_stage`, `treatment_response` and **`split`** (development | validation_study |
validation_cancer). `obsm["X_harmony_full"]`, `obsm["X_umap_full"]` are the deposited FULL-atlas
embeddings, not lineage-specific ones.

**Memory.** The full lymphoid tier is ~16 GB in memory. Prototype on `small`; for full-tier work open
with `anndata.read_h5ad(path, backed="r")`, subset rows by `obs`, then `.to_memory()`. Never load two
full tiers at once.

## 4. Standing rules (supervisors and validators enforce these)
A violation that changes a number, a verdict or what a finding may claim is a REVISE. A missing
disclosure that changes nothing (e.g. a correct Stage 1 exemption not stated) is a `note` on an ACCEPT,
and the curator records it with the knowledge entry.
1. Every number comes from a command you ran and a script saved in your `files_dir`.
2. State the unit of replication (donor/sample/study/cancer) and n first; cells are not replicates.
3. **From Stage 2 on, development uses only `split == "development"` cells and benchmark rows with role
   `development`.** Validation data is touched only by the frozen scorer or by a validator. Stage 1
   reproduction tasks follow the published method (whole atlas, the authors' filters) and are exempt;
   say so in `replication_structure`.
4. A negative result is a result; a blocked task is reported as blocked, never as a negative.
5. Anything you supply from memory (marker lists, thresholds, citations) goes in `analyst_supplied`.
6. Transcript is not protein; co-expression is not regulation; a cluster name is not evidence.
7. New composition analyses use unsorted samples (`sorting == "none"`) unless the task says otherwise;
   Stage 1 reproductions use whatever filter the published figure used.
8. Do not modify `data/`, `benchmarks/score.py`, `benchmarks/*.csv`, the split file, or anything
   under `$TCELL_DATA`. Their hashes are stamped into the campaign at `init`; a mismatch invalidates
   every result scored with them.
9. **Name a cell population and you must define it (Masopust 2026, Box 2).** If your submission uses a
   population name that is not in `campaign/state_vocabulary.csv` — the ten frozen canonical states plus
   the published Masopust, Chung, Januszyk, Zheng, GSE286827, GSE266919, GSE179994 and ProjecTILs labels —
   the submission must define it at marker level in `analyst_supplied`: the name, plus at least two gene or
   protein markers with direction, in the style of Masopust's own single-cell example ("the cells in a
   cluster distinguished by elevated TCF7, PDCD1 and CXCR5"). "The cluster with the highest exhaustion
   score" is not a definition. The submit hook enforces this at every stage and refuses the payload
   otherwise (`campaign/hooks.py`, `box2_problems`; run `python campaign/check_box2_gate.py` to see it
   fire). The four vocabularies and where the benchmark's ten states are coarser than the published
   definitions are in `docs/nomenclature.md`; read it before inventing a name. Rule 6 still applies on
   top: defining a name makes it legible, it does not make it real.

## 5. Where things go
- Your outputs: the packet's `files_dir` (inside `$CAMPAIGN_STATE`), nowhere else.
- Reusable pipelines an accepted task produced may be copied into `methods/<task-id>/` by the
  orchestrator at the end; workers do not commit to the repo during the campaign.
- `results/`, `knowledge_base/`, `discovery/` in the repo are written by the orchestrator from the
  campaign state after the run (`python harness/cli.py kb`, filed reports, tournament ranking).

## 6. If something is broken
If an input file is missing, a hash does not match, or the environment fails, set `blocked=true`
with the exact error and submit. Do not work around a frozen input.
