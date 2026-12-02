# Methods digest — Yoon et al. 2026 (Anthropic)

**Autonomous AI agents discover reverse transcriptases with tandem repeat arrays.** Yoon PH, Athukoralage JS, Ameisen E, Kauderer-Abrams E, Perry NT, Durrant MG. The work was released as an Anthropic technical report on 23 Sep 2026 (40 pp). It is also posted on bioRxiv as doi:10.64898/2026.10.05.755809 (v1); the DOI comes from the bioRxiv listing. The digest was written from the 40-page PDF (md5 71916c2f91370fd5d9b68a7e21e68bcb). It has not been checked byte-for-byte against the bioRxiv v1 file. Page references are PDF pages, which match the printed page numbers.

This digest is for the **harness architecture**, which is why the paper is foundational for the T-cell campaign. The biology (the ART family) is summarised only briefly.

## 1. Agent roles (p.3, Fig. 1A p.4, Methods p.28)
- **Launch agent.** Turns the research brief (Supplementary Note 1) into a chain of 5 stages, each closed by scripted completion checks: input assembly → database sweep → RT classification → neighbourhood census → deep dives. No task of a later stage opens before the earlier stage completes.
- **Worker.** One Claude Code instance per task. It writes a plan, executes it, and submits a written summary together with code and data files.
- **Supervisor.** A second agent that reviews the plan, the summary and the edited files, then accepts the work or returns it for revision. It can open new tasks from what it observed.
- **Curator.** After each completed task, reads the brief and the worker summary and writes the findings into a shared knowledge base. Relevant entries are injected into the prompts of later workers and supervisors.
- **Editor.** Reviews each report before it is filed.
- **Shared record.** Plans, results, reviews and scripts are committed to a version-controlled record that every agent can read. The campaign ends when no task can be dispatched.

## 2. Review loop and follow-up generation
- **Revisions:** worker and supervisor iterate. Of 119 tasks, 49 were revised at least once (p.28).
- **Triage of follow-ups:** follow-ups proposed by workers or supervisors go into a triage queue. The harness releases each one or rejects it with a written reason (p.28).
- **Classifying follow-up origin:** a Claude instance labelled each follow-up as worker-proposed or supervisor-originated, given the parent brief and summary plus the child brief. It was run twice; 6 discordant calls were settled by reading the records (p.30).
- **How ART was found:** a supervisor-written brief asked the next worker to look for a retron-type ncRNA upstream of the RTs (p.31). The worker read the raw DNA returned by a `contig_get` call and saw a tandem repeat array "by eye" (Fig. 1E, p.4). Neither that brief nor the research brief mentioned repeats or arrays (p.31).

## 3. Campaign statistics (p.3, p.30)
| Quantity | Value | Page |
|---|---|---|
| Tasks | 119 (107 completed, 10 rejected at triage, 2 stalled) | p.30 |
| Task origin | 5 seeded from brief stages; 16 deep dives seeded from promoted families; **98 follow-ups opened by agents** | p.30, Fig. 1A |
| Task type | 1 input assembly, 96 analysis, 22 report writing/revision | p.30 |
| Sessions | 949 = 1 launch + 414 worker + 375 supervisor + 107 curator + 52 editor | p.30 |
| Agent-hours | 76.9 (63.7 in worker sessions); "77" in the main text | p.3, p.30 |
| Tokens | 215.6 M = 11.3 M uncached input + 14.9 M output + 189.5 M cache-write (cache reads excluded) | p.30 |
| Wall clock | 21.5 h, no human intervention | p.3 |
| Reports | 19 (16 for the 17 candidate families, two sharing one report, + 3 new RT lineages) | p.3 |
| Report ranking | Round-robin tournament of 342 games judged by an LM (weights: impact 0.35, novelty 0.30, soundness 0.25, actionability 0.10; soundness ≤2 loses automatically), fitted with Bradley–Terry. The ART report ranked 3rd (32 wins in 36 games) | p.30–31 |
| Infrastructure | Up to 58 concurrent sessions; sandbox with 60 CPU cores, 192 GiB RAM, no GPU; GPU queue for 19 structure jobs | p.28 |
| Tool use | 7,578 shell commands, 696 database queries, 131 literature searches, 61 web requests | p.28 |
| Skills | About 140 written method guides, of which 15 were consulted; 7 cover metagenomic surveys (counting independent occurrences, operon scoring, adjudicating candidates, testing novelty claims, annotating unknown families, proposing mechanisms with counterfactual evidence, neighbourhood figures) | p.28 |

## 4. Funnel (scientific pipeline, p.3, p.29–30)
- **Database:** 1,939,242,578 protein clusters at 50% identity.
- **Search:** 52 profile HMMs found 3,391,714 candidate RTs; 203,381 were retained after filters fixed in advance on reference RTs, clustering to 198,290 RT clusters.
- **Classification:** 9 RT classes.
- **Neighbourhood census:** 7,308 anchors, 10,983 loci and 3,564 recurring partner families.
- **Promotion:** filters fixed by the worker before the census was run left 46 families, of which 13 were controls. 16 families were promoted, plus a 17th from a follow-up task.
- **Outcomes:** 3 confirmed partners, 14 set aside, and 3 new RT lineages, including ART.
- **Post-campaign work:** analyses after the campaign were human-directed interactive sessions (p.31), not autonomous.

## 5. Rerun / stochasticity result (p.8, p.10, Methods p.38)
- **Reruns:** the same harness and brief were relaunched 10 more times.
- **What was searched:** all replicate task records (n = 3,084), reports and session transcripts (n = 5,632). The search terms were the original campaign's identifiers: 130 RTs, 171 contigs, and phage names.
- **Result:** nearly every rerun that finished the census sampled ART loci, and in 2 reruns workers followed the lineage up. **No rerun read the upstream DNA, and the array was missed in every rerun.** The authors attribute this to the broad RT search space and the non-deterministic behaviour of the harness. Caveat stated: an ART locus on a contig outside the identifier set would not be found by this search.
- **Fixed-input benchmark** (p.10): 7 Claude models tested at 5 input levels, scored by a judge model against 10 curated ART features.
  - The 4 most capable models recognised the array in at least 90% of attempts when the loci were given in context. With files and tools, this fell to as low as 32% (Opus 5 at level 4).
  - 39% of tool-using attempts never read a contiguous stretch of at least 200 nt.
  - Recognition rose with the amount of DNA read: from 29% up to as high as 76% pooled across the four models, and as high as 96% for Mythos 5.

## 6. Lessons for the T-cell campaign harness
- A single successful campaign is one draw. The paper's own rerun shows the key observation was not reproducible across 10 relaunches. The hackathon should pre-register replicate runs, or report discovery claims as one sample from a stochastic process.
- The discovery depended on the agent directly inspecting raw data (reading DNA into context), not only on pipeline summaries. The equivalent for us is agents looking at expression matrices and marker tables, not only at UMAPs.
- Role separation between worker, supervisor, curator and editor, a triage queue for follow-ups, and a version-controlled shared record are the components to mirror. Promotion thresholds were fixed before the census ran, which is the analogue of a pre-registered scorer.
- The accounting conventions are worth copying in our report-out: tokens excluding cache reads, agent-hours, and sessions split by role.
