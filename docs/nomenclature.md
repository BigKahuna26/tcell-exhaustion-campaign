# Nomenclature: Masopust 2026 <-> Chung 2026 <-> Januszyk 2026 <-> the frozen benchmark

**Why this file exists.** Masopust et al. 2026 (*Nat Rev Immunol* 26:298-313) ask authors to state, under
a separate heading in the methods, the criteria by which each cell population in a paper was defined
(Recommendation 1 and Box 2). This campaign has three papers that each use a different T cell vocabulary
and a benchmark that uses a fourth. This file is the campaign's answer to Box 2: it is the single place
where every state name used anywhere in this repository is mapped onto the others and tied to markers.

**It changes nothing that is frozen.** `benchmarks/canonical_states.csv` is hashed into the campaign state
at `init`; the ten-state vocabulary below is reproduced here for reading, not for editing. Where this file
disagrees with `canonical_states.csv`, `canonical_states.csv` wins and this file is the bug.

**Rule for agents (the Box 2 gate).** Any cell-population name you use that is not in section 2 must come
with a marker-level definition in your submission, in `analyst_supplied`. The submit hook enforces this
(`campaign/hooks.py`, `box2_problems`); see section 6.

---

## 1. The four vocabularies

| source | scope | vocabulary | where it appears in this repo |
|---|---|---|---|
| **Masopust et al. 2026**, doi:10.1038/s41577-025-01238-2 | human + mouse, all T cells | subset definitions v1.0 (Tables 1-6) and an alternative modular nomenclature | the reference standard; `docs/literature/masopust2026.md` |
| **Chung et al. 2026**, *Nature* 651:1077, doi:10.1038/s41586-025-09989-7 | mouse CD8, LCMV Armstrong + Clone 13; human arm in tumours | nine states: Naive, TE, MP, TEM, TCM, TRM, TEXprog, TEXeff, TEXterm | Stage 3 ground truth; `reference/chung_tf_reference.csv`, `benchmarks/STAGE3_PREREG.md` |
| **Januszyk et al. 2026**, *Nature*, doi:10.1038/s41586-026-11270-4 | human + mouse pan-cancer TME atlas | 45 human subpopulations, of which **three** are CD8 T cell states | the primary substrate; `obs["cellType_fine"]` in every Januszyk tier |
| **the frozen benchmark** | human CD8 only | ten canonical states | `benchmarks/canonical_states.csv`, every `predictions/*.parquet` |

Species and assay differ across all four. Masopust's definitions are protein/flow and migration-assay
definitions; Chung's states are sorting gates on surface protein plus LCMV tetramers; Januszyk's labels are
scRNA-seq cluster names; the benchmark's states are scRNA-seq calls scored against author cluster labels.
**A transcript is not the protein the definition names.** Masopust's own caveat on the exhaustion table is
that markers and the distinctions between TEX subsets "vary by context", especially in humans.

## 2. The frozen ten-state benchmark vocabulary

Exactly these, lowercase, from `benchmarks/canonical_states.csv`:

`naive`, `memory`, `effector`, `trm`, `tpex`, `tex`, `isg`, `proliferating`, `mait`, `other`

## 3. The four-column mapping

One row per Masopust v1.0 subset that can occur in a CD8 tumour-infiltrating dataset. `--` means the
vocabulary has no term for it. Januszyk labels are the literal `cellType_fine` strings.

| Masopust v1.0 subset | Chung state | Januszyk published label | benchmark canonical state | note |
|---|---|---|---|---|
| Naive T (T<sub>N</sub>) | Naive | -- | `naive` | Januszyk's human lymphoid atlas has no naive CD8 subpopulation |
| T stem cell memory (T<sub>SCM</sub>) | -- | -- | `naive` or `memory` (undecidable) | Masopust: T<sub>SCM</sub> share many markers with naive T cells; the benchmark cannot separate them |
| Memory T (T<sub>M</sub>), unresolved | MP | `Lym T CD8+/GZMK+` (part) | `memory` | Chung's MP is an acute-infection memory precursor, not a tumour state |
| T central memory (T<sub>CM</sub>) | TCM | -- | `memory` | **lumped** -- see 4.2 |
| T effector memory (T<sub>EM</sub>) | TEM | `Lym T CD8+/GZMK+` (part) | `memory` | **lumped** -- see 4.2 |
| T<sub>EMRA</sub> (CD45RA+ effector memory) | -- (term not applied to mice) | -- | `effector` | **re-routed** -- see 4.2 |
| Effector T / short-lived effector (SLEC, terminal effector) | TE | -- | `effector` | **lumped with T<sub>EMRA</sub>** -- see 4.2 |
| Activated T (T<sub>A</sub>) | -- | -- | no state (`proliferating` / `isg` carry parts) | Masopust: "activated" implies recent TCR stimulation, not a fate |
| T resident memory (T<sub>RM</sub>) | TRM | -- | `trm` | 1:1 in name only -- see 4.4 |
| exT<sub>RM</sub> | -- | -- | -- | phenocopies T<sub>EM</sub>/T<sub>CM</sub>; invisible to scRNA |
| T peripheral memory (T<sub>PM</sub>) | -- | -- | `memory` | Masopust: currently no definitive markers |
| Progenitor / precursor exhausted T (T<sub>PEX</sub>) | TEXprog | -- | `tpex` | the one clean 1:1 mapping |
| Intermediate / effector-like exhausted T (T<sub>EX-int</sub> / T<sub>EX-eff</sub>) | TEXeff | `Lym T CD8+/GZMB+` (part) | `tex` | **lumped** -- see 4.1 |
| Terminally differentiated exhausted T (T<sub>EX-term</sub>) | TEXterm | `Lym T CD8+/GZMB+` (part) | `tex` | **lumped** -- see 4.1 |
| MAIT cell | -- | -- | `mait` | Masopust Table 6; MR1 tetramer is the definition, `SLC4A10`/`TRAV1-2` the transcript proxy |
| iNKT, gamma-delta T | -- | -- | `other` | |
| Anergic T, virtual memory (T<sub>VM</sub>) | -- | -- | -- | mouse-defined; not used in this campaign |
| -- (not a Masopust subset: a program) | -- | `Lym T CD8+/ISG15+` | `isg` | interferon-stimulated program, any lineage position |
| -- (not a Masopust subset: a cell-cycle state) | -- | -- | `proliferating` | Masopust treats Ki67+ as a marker of activated T cells, not a subset |

Chung's nine states in full, for the Stage 3 ground truth: **Naive, TE, MP, TEM, TCM, TRM** (LCMV-Armstrong,
acute) and **TEXprog, TEXeff, TEXterm** (LCMV-Clone 13, chronic). Only TRM, TEXprog, TEXeff and TEXterm have a
benchmark state that is not a lump; MP and TE are acute-infection mouse states with no human tumour analogue.

The frozen Januszyk-label baseline (`benchmarks/baselines/januszyk_transfer.py`) implements exactly three of
these edges: `Lym T CD8+/GZMB+` -> `tex`, `Lym T CD8+/GZMK+` -> `memory`, `Lym T CD8+/ISG15+` -> `isg`.
By construction it can never call `tpex`. That is the whole point of the campaign.

### The benchmark's ten states, read in the other direction

| benchmark state | absorbs (Masopust v1.0) | loses |
|---|---|---|
| `naive` | T<sub>N</sub>, and T<sub>SCM</sub> in practice | self-renewal capacity (T<sub>SCM</sub>) |
| `memory` | T<sub>CM</sub>, T<sub>EM</sub>, T<sub>PM</sub>, exT<sub>RM</sub>, MP | recirculation route, lymph-node homing, T<sub>EM1</sub>/T<sub>EM2</sub> |
| `effector` | effector T / SLEC / TE **and** T<sub>EMRA</sub> | the difference between a differentiation state and a memory subset |
| `trm` | T<sub>RM</sub> | organ-specific marker variation; residency itself (see 4.4) |
| `tpex` | T<sub>PEX</sub> | nothing material |
| `tex` | T<sub>EX-int</sub> / T<sub>EX-eff</sub> **and** T<sub>EX-term</sub> | the progenitor-to-terminal end of the axis (see 4.1) |
| `isg` | -- (orthogonal program) | lineage position of the ISG+ cell |
| `proliferating` | -- (orthogonal program) | lineage position of the cycling cell |
| `mait` | MAIT | -- |
| `other` | iNKT, gamma-delta, NK-like (Zheng `Tk`) | everything |

## 4. Where the benchmark vocabulary is coarser than Masopust

### 4.1 `tex` does not separate intermediate/effector-like from terminally differentiated exhausted cells

This is the most consequential loss in the whole campaign.

Masopust defines **two** post-progenitor exhausted subsets. T<sub>EX-int</sub>/T<sub>EX-eff</sub> cells are
PD-1+ TOX+ TIM3+ T-bet+ granzyme B+ perforin+ IFNg+ CX3CR1+, TCF1-, SLAMF6-, CD101-; they leave lymphoid
tissue, retain antitumour function, and PD-1-directed immunotherapy increases their generation.
T<sub>EX-term</sub> cells are PD-1+ TOX+ TIM3+ granzyme B+ CD39+ 2B4+ **CD101+**, TCF1-, SLAMF6-,
**CX3CR1-**, CXCR3-; they have little proliferative capacity and reduced, altered effector function. CD101
and CX3CR1 run in opposite directions between the two. In cancer, Masopust note that T<sub>EX-term</sub> are
often called "dysfunctional" T cells.

The benchmark collapses both into `tex`. Consequences that must be stated in any Stage 3 result:

* **Chung's central contrast is TEXterm versus TRM, not TEX versus TRM.** The 34 TEXterm single-taskers in
  `reference/chung_tf_reference.csv` come from a second-round TEXterm-vs-TRM test; Chung's therapeutic claim
  is that knocking out Zscan20 or Jdp2 enhances tumour control *without* interfering with TRM formation.
  Criterion **C3** of `benchmarks/STAGE3_PREREG.md` (AUROC, 34 TEXterm single-taskers vs 20 TRM
  single-taskers) is therefore scored against a mouse label the benchmark's human vocabulary cannot express.
* A method that calls all post-progenitor exhausted cells `tex` is **correct under the frozen vocabulary**
  and still mixes Chung's TEXeff and TEXterm. Criterion **C1** (recovery of the 34 TEXterm single-taskers as
  "TEX-selective in human") is a recovery rate against a lumped class and must be reported as such.
* Any Stage 3 method that resolves TEXeff from TEXterm inside `tex` is doing something the benchmark does not
  ask for and cannot score. That is allowed and interesting, but the new division is an **agent-invented
  state name** and falls under the Box 2 gate in section 6: define it with markers.
* `canonical_states.csv` already says this out loud: `tex` is "Terminally exhausted (including
  transitory/intermediate exhausted) cells".

### 4.2 `memory` does not separate T<sub>CM</sub> from T<sub>EM</sub>, and T<sub>EMRA</sub> is not in it

`memory` is defined in `canonical_states.csv` as "Central and effector memory CD8 T cells not committed to
the exhaustion lineage". It therefore lumps T<sub>CM</sub> and T<sub>EM</sub>, which Masopust separates on
lymph-node homing receptors (T<sub>CM</sub> CD62L+ CCR7+; T<sub>EM</sub> CCR7- CD45RA-), and it also absorbs
T<sub>PM</sub> and exT<sub>RM</sub>, which have no benchmark state at all. Masopust further note that some
investigators split T<sub>EM</sub> into CD27+ (T<sub>EM1</sub>) and CD27- (T<sub>EM2</sub>); the benchmark has
no term for either.

**Correction to a common assumption:** T<sub>EMRA</sub> is *not* inside `memory` in this benchmark. Both
`canonical_states.csv` (`effector` = "Cytotoxic effector / effector-memory RA (TEMRA) cells") and
`canonical_maps.csv` (Zheng `CD8.c07.Temra.CX3CR1` -> `effector`) route it to `effector`. So the coarsening is
two-sided: `memory` loses the T<sub>CM</sub>/T<sub>EM</sub> axis, and `effector` conflates a *differentiation
state* (Masopust's effector T cell / SLEC / Chung's TE) with a *memory subset* (T<sub>EMRA</sub>), which
Masopust explicitly flags as one of the ambiguities of the word "effector".

Practical consequence: a human tumour `effector` call carries no information about whether the cell is a
short-lived effector or a CD45RA+ memory cell, and `CX3CR1` is a marker of both T<sub>EMRA</sub> and
Masopust's T<sub>EX-int</sub>. Do not use CX3CR1 alone to argue any of these three.

### 4.3 `isg` and `proliferating` are programs, not subsets

Neither is a Masopust subset. Masopust lists Ki67+ among the markers often used for *activated* T cells and
treats interferon exposure as a stimulus that can transiently give resting memory cells effector molecules
without further differentiation. In the benchmark they are mutually exclusive top-level states, so an
ISG-high T<sub>EX-term</sub> cell and a cycling T<sub>PEX</sub> cell each lose their lineage position. This is
exactly the bundling problem Masopust's alternative modular nomenclature is designed to avoid: the modular
schema annotates individual properties rather than forcing a cell into one idealised subset. Agents reporting
an ISG+ or cycling population should say which lineage it sits on and how they know.

### 4.4 `trm` names a migration property that scRNA-seq cannot measure

Masopust define T<sub>RM</sub> as memory T cells that reside in one tissue without recirculating, state that
the proxy markers are imperfect, and list the assays that actually establish residency: organ
transplantation, transfer into blood, comparing TCR sequences across organs, and in mice parabiosis or
photoconversion. None is available in a tumour scRNA-seq deposit. They also warn that T<sub>RM</sub> markers
vary by organ, stimulation history and environmental perturbation. A `trm` call in this campaign is a
transcriptional-phenotype call (`ZNF683`, `ITGAE`, `CXCR6`), not a residency call, and must be worded that
way. Chung's TRM, by contrast, is a sorted mouse population (CD69/CD103 gating), which is why Chung's
TRM-versus-TEXterm contrast is sharper than anything the human benchmark can reproduce.

### 4.5 `other` is a sink, and its contents are not a discovery

`other` absorbs NK-like CD8 cells (Zheng `CD8.c08.Tk.TYROBP`, `CD8.c09.Tk.KIR2DL4`), gamma-delta T cells and
anything outside the vocabulary. A large `other` fraction is a property of the vocabulary, not a finding.

## 5. Marker definitions used in this campaign

Short form, from the Masopust tables, for the states the benchmark actually calls. Human markers unless
noted. These are protein/flow definitions; the transcript proxies the benchmark scores against are in
`benchmarks/canonical_states.csv` and the measured per-label detection rates are in
`benchmarks/marker_detection_by_label.csv`.

| state | Masopust markers (human) | known transcript hazard in this campaign |
|---|---|---|
| naive | CCR7hi CD45RA+ CD45RO- CD95- | -- |
| T<sub>CM</sub> | CD62L+ CCR7+; also CD27+ CX3CR1- CD45RO+ CD45RA- | CD45 isoforms are not resolvable from standard 3'/5' scRNA |
| T<sub>EM</sub> | CCR7- CD45RA-; CD62L may be altered by processing | -- |
| T<sub>EMRA</sub> | CCR7- CD45RA+; also CD27- CX3CR1hi CD57+ | routed to `effector`, not `memory` |
| T<sub>RM</sub> | KLF2lo CD69+ CD62L- CCR7-; also CD103+ TCF1lo CD49a+ CD101+ CXCR6+ | residency needs a migration assay (4.4) |
| T<sub>PEX</sub> | PD-1+ TOX+ TCF1+ BCL6+ SLAMF6+ CXCR3+ LEF1+ CD28+ CD73+ XCL1+ CXCR5+, TIM3- CD39- granzyme B- | CXCR5 is often cleaved by collagenase (Masopust); `PDCD1`/`TOX`/`TCF7` joint transcript detection is 0.2-0.5% in author-labelled Tpex (`benchmarks/label_definitions.md`) |
| T<sub>EX-int</sub>/T<sub>EX-eff</sub> | PD-1+ TOX+ TIM3+ T-bet+ granzyme B+ perforin+ IFNg+ CX3CR1+, TCF1- SLAMF6- CD101- | lumped into `tex` |
| T<sub>EX-term</sub> | PD-1+ TOX+ TIM3+ granzyme B+ CD39+ 2B4+ CD101+, TCF1- SLAMF6- CX3CR1- CXCR3- | lumped into `tex` |
| MAIT | CD3+ MR1-5-OP-RU tetramer+; in blood CD161+ Valpha7.2+ may suffice | tetramer is the definition; `SLC4A10`/`TRAV1-2` is a proxy |

Two notations for the same cell: Masopust's Table 5 writes **T<sub>PEX</sub>**, while Box 2's worked example
uses the modular form **T<sub>Xp</sub>** for a progenitor-exhausted CD8 population. This repository uses
`tpex` everywhere and treats `TPEX`, `TXp`, `Tex-prog`, `TEXprog` and "stem-like PD-1+ T cells" as the same
state for reading purposes only; predictions must use the literal string `tpex`.

## 6. The Box 2 gate (enforced at submit)

Masopust Box 2 asks authors to state, in the methods, the criteria by which each named population is
defined, and gives worked examples - including one for scRNA-seq, where the authors define a progenitor
exhausted population as the cells in a cluster distinguished by elevated `TCF7`, `PDCD1` and `CXCR5`.

The campaign enforces that literally:

> **If your submission names a cell population that is not in the published vocabulary
> (`campaign/state_vocabulary.csv`), the submission must define it at marker level in
> `analyst_supplied`, or `submit` refuses it.**

What counts as a definition: an `analyst_supplied` entry whose `what` names the population and whose text
gives at least two gene or protein markers with direction (`TCF7+`, `HAVCR2-`, `CD101 high`, `CXCR6hi`), in
the style of Box 2 Example 3. "A cluster with high exhaustion score" is not a definition. The rule applies
to every stage and every role that submits a worker payload; `campaign/check_box2_gate.py` runs the gate on
worked examples so the operator can confirm it fires before the campaign starts.

What is already in the published vocabulary and needs no definition: the ten canonical states, the Masopust
v1.0 names in section 3, Chung's nine state names, Januszyk's `cellType_fine` labels, and the author cluster
labels of every staged benchmark dataset (Zheng `CD8.cNN.*`, GSE286827 `Tpex1`/`Tpex2`/`Tex`/`HSP+`/`IFN+`/
`Prolif`, GSE266919 `CD8_*`, ProjecTILs `CD8.*`). The full list is `campaign/state_vocabulary.csv`.

Two normalisation rules the gate applies, so that it fires on real inventions and not on ordinary prose:
a trailing `-like` is stripped before lookup (`Tpex-like` resolves to the published `tpex`), and names are
compared case- and punctuation-insensitively (`TEX-term`, `TEXterm` and `Tex_term` are one name). Its one
known blind spot is an invented name written in **all** capitals: the gate skips all-caps tokens so that
gene symbols (`TOX`, `TCF7`, `TNFRSF9`) are never mistaken for populations. `TEXGLYCO` would pass the hook
and still violate standing rule 9.

Standing rule 6 of `AGENTS.md` still applies on top of this: a cluster name is not evidence. Defining a name
makes it legible; it does not make it real.

## 7. Sources

* Masopust D. et al. Guidelines for T cell nomenclature. *Nat Rev Immunol* **26**, 298-313 (2026).
  doi:10.1038/s41577-025-01238-2. Subset definitions v1.0 Tables 1-6; Box 1 (2020 Keystone Banff outcomes);
  Box 2 (defining cell names in the methods). Digest: `docs/literature/masopust2026.md`.
* Chung H. K. et al. Atlas-guided discovery of transcription factors for T cell programming.
  *Nature* **651**, 1077 (2026). doi:10.1038/s41586-025-09989-7 (CC BY 4.0).
  Digest: `docs/literature/chung2026.md`.
* Januszyk M. et al. *Nature* (2026). doi:10.1038/s41586-026-11270-4.
  Digest: `literature/digests/digest_januszyk2026.md`.
* `benchmarks/canonical_states.csv`, `benchmarks/canonical_maps.csv`, `benchmarks/label_definitions.md`
  (frozen; the authority for every benchmark state).
