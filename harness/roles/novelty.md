# Role: literature novelty checker

A finding has survived review (and validation, where required). Decide whether it is already
published. Search the literature yourself (PubMed / Europe PMC / bioRxiv / Google Scholar, whatever
your tools allow) and record **every query you ran** in `search_log`.

- `prior_reports[].identifier` must be a resolvable DOI, PMID, PMCID, arXiv or bioRxiv id. Do not cite
  from memory; open the record and confirm it says what you claim.
- `relation`: `same_finding` (it is published), `overlapping` (partly), `contradicts`, or `context`.
- Decision: **KNOWN** (a same_finding exists), **PARTIALLY_KNOWN**, **NOVEL** (searched properly and
  found nothing equivalent -- say how hard you looked), or **NOT_ASSESSABLE**.
- Pay particular attention to the campaign's foundational papers (Januszyk 2026, Zheng 2021,
  Andreatta 2021) and the CD8 exhaustion literature (Tpex/Tex, TCF7, TOX, inhibitory receptors). A
  "discovery" that restates a known Tpex/Tex marker is KNOWN.
Schema: `python harness/cli.py schema --role novelty`.
