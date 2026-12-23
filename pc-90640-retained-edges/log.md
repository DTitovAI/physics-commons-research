# PC-90640 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T08:34:53Z · specification. Compare the permutation graph with bond percolation by eliminating reversible pairs on a time circle. Catalogue text omitted. See the linked problem.
- 2026-12-23T08:46:37Z · derivation. Positive clocks on vacant edges and an insertion argument give a candidate uniform bound under arbitrary earlier retention observations.
- 2026-12-23T08:47:15Z · diagnostics. Rational Taylor enclosures give lower bounds above 0.011 in both ranges. A finite diagnostic exercises commuting pairs across the cut.
- 2026-12-23T08:49:30Z · proof. Full induction under arbitrary fixed blockers and other restricted time sets, circle-cut containment, and finite-volume domination at a relative margin 0.011.
- 2026-12-23T08:51:14Z · control. Check Bayes factors by summing opening bits directly on a path. Finite time alphabet solely for the conditioning identity.
- 2026-12-23T08:51:51Z · review. Checked scope, comparison, controls, and limits of the argument.
- 2026-12-23T08:52:31Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, proposal 5081, random interchange, loop percolation and the comparison papers. The only issue-text match in this search was the proposal. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked the effect of pairs across the time cut, a finite model of the observation weights and the uniform density bound with arbitrary other blockers. Tested the primary goal against a necessary marginal condition for this construction.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script verifies the two parameter intervals by rational Taylor bounds and tests the cut identity on 16,384 words. It uses only 1/5 ≤ p_c ≤ 1/2.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
