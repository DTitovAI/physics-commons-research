# PC-90611 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T21:11:52Z · selection. Compare the unrestricted conjecture in 4692 with Flammant 2609.03492v2 and Jorritsma 2612.12949v1. The star precludes the naive epsilon bound. Test a first-hit allocation during an exploration of the source and the sign of the no-hit hazard via conditional association. Goal uniform convergence for arbitrary graphs, stop at the precise uncontrolled dependence if needed.
- 2026-12-22T21:12:54Z · attempt on boundary weights. For a fixed order of the boundary the distribution of the first hit can shift in an unfavorable direction after a frontier edge opens. The conditional association estimate for each prefix contains an inverse no-hit probability. Test a weighted sparse subset of targets via the cluster inequality, to remove dependence on multiplicity.
- 2026-12-22T21:14:18Z · decreasing hull. Under a common threshold coupling the no-success event D is decreasing. Set D_v to the downward closure of D intersect {o connected to v}. It is the event that some o-to-v path can be forced open while retaining D. These events are decreasing, constant over connected vertices, with small marginals on B. Look for a comparison between P(D_o,H) and those marginals.
- 2026-12-22T21:17:23Z · saturated cores. For a short certificate family, grow nonnegative weights with caps A^(k-|U|) P(U) at every core. Every certificate contains a saturated core. Conditional on a saturated core the completion count has relative variance at most (1+1/A)^k-1. Need exponentially small lower tail by Janson to offset the cost of union over the cores. A successful completion need not be independent of other completions.
- 2026-12-22T21:18:06Z · outline. Matched upper and lower order in epsilon for every fixed witness length. Test the exact cap, ordered overlap sum and the root normalization on parallel and cyclic graphs.
- 2026-12-22T21:19:00Z · proof. Used the ordered-pair Janson estimate with the empty-core normalization factor retained. Obtained the two-sided order for fixed k and a tail term for general graphs.
- 2026-12-22T21:20:35Z · extension. Tested the length restriction by substituting arbitrary independent two-terminal networks, then proved a subfamily composition inequality for dependent marks on independent layers. Repeated use of the same bits blocks the last reduction in general.
- 2026-12-22T21:21:54Z · tests. The cap construction, conditional second moments, distinct cycle and parallel-edge choices, and failure counts on trees were checked using exact rational arithmetic.
- 2026-12-22T21:23:18Z · review. Checked conditioning, degenerate cores, the actual open-distance condition, and the limitation of composition when layers share edges.
- 2026-12-22T21:23:50Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Flammant, missed boundary, boundary events, Kozma–Nitzan, arXiv:2609.03492 and arXiv:2612.12949. The search in the submission texts found the proposal itself. The common-target connection inequality concerns a special family of marks. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Allow all marks to fail together, check cores of zero size and overlapping completions, and compare open and deterministic path lengths. Explicit tree enumeration tests the sharpness mechanism.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact tests covered 1,020 set-system parameter combinations, 512 multigraph configurations with cutoffs, and three tree examples including the five-leaf case in the question.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
