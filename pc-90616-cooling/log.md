# PC-90616 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T22:17:23Z · selection. PC-90616. Compare the whole radial variational problem in proposal 4913 to the known proof of nonconcavity. The target requires a global maximum throughout an explicit interval.
- 2026-12-22T22:18:23Z · outline. Test a normalized radial map for a global uniqueness and derivative enclosure.
- 2026-12-22T22:20:57Z · reduction. Reduced uniqueness to an orthogonal trace and positive curvature to a variance. Floating estimates guided the interval choice.
- 2026-12-22T22:23:27Z · enclosure. First exact certificate. One surviving window in gamma, all three signed tests pass. Try widening the energy range.
- 2026-12-22T22:24:39Z · transition. A separate approach to the jump. Floating KL comparisons motivate a dynamic bound on the shell masses with convex interpolation.
- 2026-12-22T22:28:20Z · interpolation. The one-cut dual failed to separate. Two cuts with an affine middle and conditional Gibbs give a gap in floating trials. Design the rigorous max-plus recurrence.
- 2026-12-22T22:29:49Z · gap. The two-cut certificate excludes Q=.0215 by strict entropy comparison. The first log grid failed its discrete concavity test, so the range-reduced log now uses fourteen more bits internally. Seek a tighter jump enclosure.
- 2026-12-22T22:33:30Z · proof. Proof in two independent parts after radial reduction. Tightened jump interval using separate endpoint support tests, including grid cells with extreme masses. Undefined-behavior builds passed.
- 2026-12-22T22:40:44Z · review. Independent vertex, rational secant and exhaustive Bellman update tests. Refined grids retain the inequalities. The small-grid stress file uses the final jump code with N=P=30 as small.cpp.
- 2026-12-22T22:41:11Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, softened gravity, microcanonical entropy, negative specific heat, negative heat capacity, arXiv:0902.2413 and cond-mat/9911107. The matches were proposals 4231 and 4913, a [spin glass submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4333) and a [clock submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4374). No solution indexed to PC-90616 was located. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked the secant identity and the weight optimization separately. Compared the fast recursion with exhaustive small-grid searches. Tested loss of the outer baseline and repeated both certificates on finer grids.

Final reproduction in this folder used Python 3.9.6 and a C++17 compiler with 128-bit integers.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The computer-assisted proof includes integer bounds for all inverse-temperature brackets and a separate entropy certificate covering 500,500 mass cells. Both passed locally, including additional runs with refined grids.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
