# PC-90643 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T08:10:08Z · specification. Seek a uniform positive density from all-one initial data by controlling coalescence of space-time errors. Compare with existing bounds on the deterministic NEC rule with one-sided faults. Catalogue text omitted. See the linked problem.
- 2026-12-23T08:15:55Z · derivation. Adapted the three-colour pole construction. Considered coarse displacement costs, then contracted one matching and retained directed endpoint information.
- 2026-12-23T08:18:56Z · budget. Subtracted overlap before summing trees and evaluated the sufficient inequality with rational parameters.
- 2026-12-23T08:21:22Z · proof. Derived the two budgets for the projected tree, the three cases of the overlap sum and a rational fixed supersolution.
- 2026-12-23T08:22:46Z · diagnostics. Verified the rational supersolution, finite overlap sums, local inequalities, small cones and forced-error graph contractions.
- 2026-12-23T08:24:34Z · review. Audited coincident poles, missing first-step matches, slot assignments, distinct errors and comparison scope.
- 2026-12-23T08:24:58Z · limitation. Bounded the cost of the relaxed recursion uniformly in both parameters. This isolates the need to retain extra geometry to reach the primary target.
- 2026-12-23T08:25:34Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, proposal 4990, Toom contours, noise, the NEC rule and the source papers. The oscillator and Sweep tasks use distinct models. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked coincident poles, missing first-step matches, disconnected endpoint graphs, repeated sites after relaxation, the one- and two-child overlap and the limit of the scalar recursion.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks exact arithmetic, 50,421 local cost cases, finite overlap sums, all 1,024 three-layer error masks and 600 deeper examples with forced errors at the last layer.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
