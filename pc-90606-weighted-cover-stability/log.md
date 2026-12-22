# PC-90606 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T21:55:36Z · selection. PC-90606, proposal 4473 by Huai-Ming Yu. No predecessor keyed to this number. Compare the unweighted theorem with the weighted question. Test edge covers on the degree-two dual and the limitations of an occupancy comparison.
- 2026-12-22T21:58:39Z · outline. Weighted cover reduction and local stability test.
- 2026-12-22T22:01:51Z · proof. Calculated the weighted pair norm. Established a normalized minor gap and propagated it through an odd cycle partition and a second matching.
- 2026-12-22T22:02:39Z · examples. Exact scaled polynomial checks at five rational activities. Enumerated 8632 labeled dual matrices in nine size and degree classes, plus chosen examples.
- 2026-12-22T22:11:29Z · review. Checked the dual weights, local minor and matching density, bridge countertest, and limits for more general degree.
- 2026-12-22T22:11:56Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Sarantis, Ferudun, arXiv:2609.17468, arXiv:2611.15486, two-regular hypergraphs and hard-core pressure. The matches were proposal 4473 and an [unrelated submission about ellipsoids](https://github.com/OpenRSI-Foundation/physics-commons/issues/1096). No solution indexed to PC-90606 was located. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Compared the activity normalization to independent subset enumeration. Checked the extremal polygon on four vertices, a bridged cubic component without a perfect matching, doubled odd regions and strict flattenings. The method stops at shared bits with more than two occurrences.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact integer comparisons cover 8,632 labeled dual graphs at five activities plus separate odd-cycle and bridge tests. The script checks the sharp inequality and equality cases.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
