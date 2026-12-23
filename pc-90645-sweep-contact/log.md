# PC-90645 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T07:42:38Z · specification. Seek a threshold of 1e-4 for independent triangle errors on the bcc torus. Test whether isolated triangles disappear in one step and how long groups with larger support can interact. Catalogue text omitted. See the linked problem.
- 2026-12-23T07:47:32Z · mass witness. Started with the geometric removal lemma in Kubica and Preskill. Derived a tree condition by ordering comparisons by geometric scale, and an exponential moment recursion. Check sharper cones and the periodic lift.
- 2026-12-23T07:53:20Z · derivation. Replaced repeated volumes by first shell costs. Used power-series inversion for the initial stages and a decreasing moment envelope for the infinite tail.
- 2026-12-23T07:53:20Z · diagnostics. Enumerated local rules, then certified the first 40 stages by integer and rational arithmetic.
- 2026-12-23T07:54:25Z · proof. Combined the lifted contact argument, bounded translations, rooted counting and infinite tail.
- 2026-12-23T07:59:12Z · periodic check. The auxiliary test initially treated residues of directed differences as increments. Lifted those differences locally before taking the join. Tested all middle-rooted connected triples on the cover and after period 36 projection. The removal times agree.
- 2026-12-23T07:59:45Z · direct substitution. Recomputed to degree nine by expanding sets of children with exact rationals, checked the class-one tree formula and the direction of coefficient rounding.
- 2026-12-23T08:00:43Z · review. Checked end conditions, possible failures, numerical factors and comparison with earlier work. Recorded the limits of the internal tests.
- 2026-12-23T08:01:12Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, proposal 5041, Sweep, toric-code threshold, Kubica and Preskill and the original paper number. The other keyword hit, #96, concerns a packing problem. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tested degenerate boxes, a singleton, incomparable outgoing edges, cancellation through a simultaneous merge, periodic seams, independent low-order series expansion and directed rounding. Using whole cubes at every stage lost the gain from classifying translations only once. The test across the periodic seam required the short lift of each edge before taking the join.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script enumerates all 63 nonempty even outgoing stars, checks 50,232 middle-rooted contact triples both on the cover and with periods, and certifies the first 40 stages by rational and integer arithmetic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
