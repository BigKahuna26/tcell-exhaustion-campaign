# Methods digest — Masopust et al. 2026, *Nature Reviews Immunology*

**Guidelines for T cell nomenclature.** Masopust D, Awasthi A, Bosselut R, Brooks DG, Buggert M, Chamoto K,
Cui W, Dong C, Farber DL, … Xue H-H, Youngblood B, Ahmed R. *Nat Rev Immunol* **26**, 298-313 (April 2026).
doi:10.1038/s41577-025-01238-2. Published online 18 November 2025. Consensus statement, 60 named authors.

**Licence: not open access, and no reuse licence verified.** The PDF carries no Creative Commons statement.
It states that Springer Nature or its licensor holds exclusive rights under a publishing agreement, with
© Springer Nature Limited 2025. Treat it as subscription content: **do not commit the PDF to this
repository and do not reproduce its tables**. Short quoted fragments with attribution only.

Digest written from the 16-page PDF, md5 `318b43ac373b66700ebf9b83bfa251da`. PDF page *n* = journal page
*297 + n*; references below give the PDF page. Everything is paraphrased unless in quotation marks.

**Role in this campaign.** Masopust is the naming authority. Every state name in this repository is mapped
against it in `docs/nomenclature.md`, and Box 2 is enforced at submit time as the Box 2 gate
(`campaign/hooks.py`).

## 1. The problem the paper is addressing

T cells vary in migration, function, proliferative and differentiation potential, longevity and potency, and
those properties are **not always co-regulated**. A limited vocabulary of idealised subsets therefore cannot
describe them, which has produced ad hoc broadening of core definitions and invented subset names that were
never uniformly delineated. The historical example given is TCM/TEM: synonymous subsets were defined by
different markers in different species (CCR7 in humans, CD62L in mice, CD45 isoforms in humans, CD95/CD28 in
non-human primates), and those markers were then read as standing for a broad range of biological properties.
TEMRA was coined on top of that for human CD45RA+ "TEM cells".

## 2. The three deliverables (p.1-2)

1. **Authors should define their terms in the methods** of each primary research report.
2. **Standardized definitions for existing subset names, v1.0**, with the common experimental criteria for
   each — Tables 1-6.
3. **An alternative "modular nomenclature"**, which annotates the individual biological properties present
   in a population with brief descriptors instead of forcing cells into a few idealised subsets (Fig. 1).
   It is offered as a path that can coexist with current practice; it deliberately gives up the verbal
   simplicity of treating memory T cells as a few homogeneous cell types.

**Box 1** records the outcomes of the 2020 Keystone T cell memory meeting in Banff, whose first
recommendation is that authors state clearly how they define relevant subsets.

**Box 2 — "Defining cell names in the methods"** (p.4) gives worked examples pairing a results sentence with
the methods sentence that defines each named population. The example that governs this campaign is the
single-cell one: a progenitor-exhausted CD8 population (written T<sub>Xp</sub> in the modular form) is defined
as all CD8+ T cells within a cluster distinguished by elevated expression of **TCF7, PDCD1 and CXCR5**. The
other two examples define CD4 naive/activated/memory populations by CD44 and CD62L plus a statement about
antigen timing, and define disseminated resident memory CD8 cells by a CD69+CD62L− phenotype **plus a
citation to the parabiont evidence** that those cells are resident.

The paper is explicit that the intention is **not** to set rules for how subsets must be defined — models and
experiments have limitations — only that the definition used be stated.

## 3. Core antigen-experience terms (p.3-4, Table 1)

* **Naive T cell** — mature, thymus-exited, never stimulated by cognate antigen outside the thymus, retains
  an undifferentiated phenotype. Human: CCR7hi CD45RA+ CD45RO− CD95−, poor IFNγ/IL-4/IL-5 production after
  5-12 h TCR stimulation. Mouse: CD62L+ CD44lo CD11alo CD122lo.
* **Effector T cell** — higher expression of effector molecules and genes characteristic of recently
  stimulated T cells. The paper lists three explicit limitations of the word: historical ambiguity about
  whether it implies terminal differentiation and a short lifespan; ambiguity about what qualifies as an
  "effector molecule"; and the observation that resting memory T cells can transiently express effector
  molecules without a proliferative burst.
* **Activated T cell** — often used as a synonym for effector but implying neither fate, longevity nor
  function; it implies recent TCR stimulation unless bystander activation is specified. Human: transiently
  CD69+ CD25hi KLF2lo, often Ki67+, HLA-DR+, CD38hi.
* **Memory T cell** — proliferated progeny of a naive T cell that has undergone activation and
  differentiation; typically long-lived and relatively quiescent, but diverse in function, location,
  migration, proliferative potential, plasticity, epigenetics and phenotype. Human: CD11ahi, often CD95+
  CD58+ CD49d+. When a cell stops being "activated" and starts being "memory" is debated.
* Also defined: **anergic T cells** (hyporesponsive, cannot make IL-2; mouse markers CD44+ FR4+ CD73+
  FOXP3− CD304+ CXCR5−) and **virtual memory T cells** (T<sub>VM</sub>, antigen-inexperienced proliferation;
  mouse CD44hi CD49dlo CD62Lhi CD122hi).

**Relevance here:** none of "effector", "activated" or "memory" is a clean scRNA-seq call, and the benchmark's
`effector` state inherits exactly the ambiguity the paper flags (`docs/nomenclature.md` §4.2).

## 4. Activated and effector CD8 subsets (p.4-5)

**SLECs**, also called terminal effector (TE) cells, are highly differentiated cytotoxic activated CD8 T
cells that die during the transition to a resting state. The paper states there are currently **no definitive
markers**, because some cells meeting the marker criteria survive that transition. MPECs and LLECs are
covered in the same section. Chung's "TE" state is this population.

## 5. Memory subsets (p.8-9, Table 4)

| subset | human markers | what it means |
|---|---|---|
| **T<sub>CM</sub>** | CD62L+ CCR7+; also CD27+ CX3CR1− CD45RO+ CD45RA− | recirculates between lymph and blood, can cross resting HEVs, often makes IL-2, retains the ability to differentiate into effector, TEM and TRM cells |
| **T<sub>EM</sub>** | CCR7− CD45RA−; CD62L− but surface CD62L can be altered during processing | lacks the homing receptors needed to cross most resting lymph-node HEVs; covers a wide range of differentiation states; some investigators split CD27+ (TEM1) from CD27− (TEM2) |
| **T<sub>EMRA</sub>** | CCR7− CD45RA+; also CD27− CX3CR1hi CD57+ | a subset of human TEM cells that express CD45RA; **the term is not applied to mice**; often poised for rapid cytolysis |
| **T<sub>RM</sub>** | KLF2lo CD69+ CD62L− CCR7−; also CD103+ TCF1lo CD49a+ CD101+ CXCR6+ | resides in one tissue or organ without recirculating; **proxy markers are imperfect** and markers vary by organ, stimulation history and environmental perturbation |
| **exT<sub>RM</sub>** | not defined in human | a TRM that differentiated and rejoined the circulation; phenocopies TEM or TCM by most markers; may retain an epigenetic imprint and (mouse) elevated CD43 |
| **T<sub>PM</sub>** | CD45RA− CCR7int CD27+ | recirculates between non-lymphoid tissues and blood; currently no definitive markers |
| **T<sub>SCM</sub>** | CD95+ CCR7+ CD27+ CD28+ CD45RA+ Eomes− | rare, less differentiated, self-renewing; **shares many markers with naive T cells** |

**Residency is an assay, not a marker.** The assays listed for identifying TRM cells are organ
transplantation, evaluating migration after transfer into blood, comparing TCR sequences across organs, and
in mice parabiosis surgery or photoconversion. Intravascular staining reports location, not migration
properties. None of these is available in a tumour scRNA-seq deposit — see `docs/nomenclature.md` §4.4.

## 6. Exhaustion subsets (p.9, Table 5) — the section this campaign depends on

Preceded by an explicit caveat: markers and the distinctions between TEX subsets "vary by context", for
example cancer versus infection, especially in humans, although the underlying principles appear consistent
across diseases and species.

* **T<sub>PEX</sub> (progenitor or precursor exhausted T cell)** — sustains T cell responses under chronic
  antigenic stimulation, self-renews in response to persisting antigen, differentiates into effector-like and
  terminally differentiated exhausted CD8 T cells, and mediates the proliferative burst after PD-1 checkpoint
  blockade. Maintains a distinct epigenetic landscape from effector and memory cells and depends on TOX.
  Mostly in secondary and tertiary lymphoid tissues. Also called stem-like or stem-like PD-1+ T cells.
  Markers: PD-1+ TOX+ TCF1+ BCL6+ SLAMF6+ CXCR3+ LEF1+ CD28+ CD73+ XCL1+ CXCR5+ (**often cleaved by
  collagenase treatment**), TIM3− CD39− CX3CR1lo/int granzyme B−.
* **T<sub>EX-int</sub> / T<sub>EX-eff</sub> (intermediate / effector-like exhausted)** — transitional cells
  arising when TPEX proliferate in response to persisting antigen or inflammatory cues. They express granzyme
  B and perforin, have antiviral and antitumour function, leave lymphoid tissue for sites of infection or
  tumours, and PD-1-directed immunotherapy enhances their generation. Heterogeneous: variably express NK
  receptors, ISGs, CXCR6 and stress genes. Markers: PD-1+ TOX+ TIM3+ T-bet+ granzyme B+ perforin+ IFNγ+
  CX3CR1+, TCF1− SLAMF6− CD101−.
* **T<sub>EX-term</sub> (terminally differentiated exhausted)** — little proliferative capacity, reduced and
  altered effector function relative to TEX-int, retains limited cytotoxicity, makes low amounts of effector
  cytokines, expresses leukocyte-recruiting chemokines. Can arise directly from TPEX as well as from TEX-int.
  **In cancer these are often called "dysfunctional" T cells.** Markers: PD-1+ TOX+ TIM3+ granzyme B+ CD39+
  2B4+ **CD101+**, TCF1− SLAMF6− **CX3CR1−** CXCR3−.

CD101 and CX3CR1 point in opposite directions between TEX-int and TEX-term; that pair is the cheapest
transcript-level handle on the distinction the benchmark's `tex` state throws away
(`docs/nomenclature.md` §4.1).

## 7. Innate-like subsets (p.10, Table 6)

**MAIT cells** — CD3+ and MR1-5-OP-RU tetramer+; in blood CD3+ CD161+ Vα7.2+ may suffice. Invariant TCRα
paired with a restricted TCRβ repertoire, recognising microbial riboflavin-derivative antigens on MR1.
**iNKT cells** — CD3+ CD1d-αGalCer tetramer+. **γδ T cells** — γδ TCR+; human blood γδ T cells mostly
Vγ9Vδ2, CD161+ NKG2A+ CCR5+, with a Vδ1+ population that is generally TIGIT+ CD31+ CD127+ CD62L+ CD49a−
CD101− NKG2D+. The benchmark has `mait` and puts iNKT and γδ in `other`.

Tables 2 and 3 cover migration/tissue terms and CD4 subsets (TH1/TH2/TH17/TFH, tTreg, pTreg, eTreg, iTreg,
TFR); neither is used by this CD8-only campaign.

## 8. What this campaign takes from the paper

1. **`docs/nomenclature.md`** — the four-column map and the explicit statement of where the frozen ten-state
   benchmark vocabulary is coarser than Masopust v1.0.
2. **The Box 2 gate** — any cell-population name in a submission that is not in the published vocabulary
   must carry a marker-level definition in `analyst_supplied`, in the style of Box 2 Example 3, or `submit`
   refuses the payload (`campaign/hooks.py`, `campaign/state_vocabulary.csv`, AGENTS.md standing rule 9).
3. **The context caveat** — every exhaustion-subset marker claim in this campaign is made in human tumours,
   which is precisely the context the paper flags as most variable.
4. **The modular argument** — a reminder that `isg` and `proliferating` are properties, not lineages, and
   that a cell can have both a lineage position and a program.
