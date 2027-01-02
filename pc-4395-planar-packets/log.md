# PC-4395 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T08:10:08Z · specification. Look for a two-dimensional unsteady flow attaining the enstrophy-limited wall-to-wall rate. Test the variational cost in transition layers. Catalogue text omitted. See the linked problem.
- 2026-12-23T08:11:32Z · derivation. Converted the target to three costs and a flux. Replaced a persistent pipe by one-sided moving profiles and balanced the width against the time of final approach.
- 2026-12-23T08:19:58Z · geometry. Specified a periodic schedule, disjoint crossing intervals, a wall source and a time-reversed upper half. Sections 1–3 of the draft.
- 2026-12-23T08:20:26Z · proof. Completed the velocity, localized divergence and first-moment estimates and converted dyadic budgets to all large P.
- 2026-12-23T08:21:56Z · diagnostics. Checked phase arithmetic, separations, edge moments, scale costs and two controls in a standalone run.
- 2026-12-23T08:24:33Z · review. Audited the two cost scalings, obstacle to exact tiling, first moment, time joins and steady versus unsteady scope.
- 2026-12-23T08:25:08Z · regularity. Checked sensitivity to temporal jumps. Periodic mollification at each fixed depth preserves the estimates by an explicit flux correction.
- 2026-12-23T08:25:32Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, wall-to-wall heat transport, enstrophy and the relevant papers. The steady and rank-constrained works were compared separately from the unsteady question. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked an independent section-current calculation, a constant-speed control, an uncompensated edge, disjointness of the moving cutoffs, time joins and smoothing of the prescribed drift.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks schedule and moment identities to 18 levels, separation inequalities, an edge-integral control and compression estimates to level 60. The proof treats all levels.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.

## Revision · 2027-01-02 06:28 UTC

Expanded the energy-space argument and gave a sufficient time-smoothing bound at fixed budget in response to #18298. Repeated the finite scheduling and cost checks. These do not integrate the heat equation. The technical selection covers the original work. This entry summarizes the revision prepared with OpenAI Codex. Compared the public moving-square and switching drafts at fd71b6d9 and clarified the attribution in review.md.
