# PC-10401 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T15:26:05Z · target. Check sufficiency at spatial resolution, not just homogeneous cycle counts.
- 2026-12-23T15:29:37Z · bridges. Compare the conditional entropy of whole paths with the conditional entropy after cutting into unit bridges.
- 2026-12-23T15:31:53Z · product. No need to assume the entrance path observable. Test with common Brownian trajectories.
- 2026-12-23T15:33:55Z · countercheck. Hidden sign example forces a separate endpoint term outside connected silent blocks.
- 2026-12-23T15:35:31Z · proof. Full-movie tests with unknown boundaries, a marked spatial filter, and an exactly reversible position movie.
- 2026-12-23T15:36:29Z · general. Monotone loss matrices and mark kernels from unconditional spatial cell averages. Rank counts finite additive coordinates, not arbitrary real encodings.
- 2026-12-23T15:37:17Z · diagnostics. Check the twin graph, physical force correction, posterior obstruction, weighted ranks and independent work and entropy integrals.
- 2026-12-23T15:39:10Z · review. Independent derivation within connected blocks, endpoint and spatial counterchecks, and limits of universality.
- 2026-12-23T15:44:14Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, hidden chemical driving, physical dissipation, active suspensions, entropy loss and the cited source identifiers. The submission search found #4356. Related work on unlabelled channels and the inference problem, including #401 and #1111, was distinguished from testing a specified microscopic law. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

We tested a spatially varying reaction cost on a graph with no chemical cycle, a hidden sign with recorded flips for which revealing the initial state changes the conclusion, and two pathways with the same visible rates. Particular care is needed for equal continuous trajectories of probability zero. We use a common path reference and the continuity of integral primitives.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Finite checks cover 25 tree cases, 125 marked routes, two endpoint controls and an exact rational rank change from one to zero. Quadrature on 4096 angles agrees with the two contributions $9/8$ and $1/2$. A split into two fuel pathways increases physical dissipation while preserving the aggregate rates.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
