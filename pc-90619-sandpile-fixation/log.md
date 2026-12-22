# PC-90619 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T22:47:39Z · selection. PC-90619. Look for a nonnegative stabilizing count at each site with zero activity at the origin, extending the strict density range beyond one half.
- 2026-12-22T22:51:00Z · outline. Flux recursion, single- and two-history drift estimates and tests.
- 2026-12-22T22:56:29Z · proof. Ray certificate, exact joint renewal estimate, compensated drift and failure boundary.
- 2026-12-22T22:59:34Z · finite-tests. Independent enumeration of embedded increments and a paired-stack test with two retained branches.
- 2026-12-22T23:03:04Z · review. Checked the scope against the proposal, reconstructed the sensitive steps and retained limitations and finite controls.
- 2026-12-22T23:03:31Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, stochastic sandpile, critical density, Manna model, fixation, arXiv:2001.04268 and arXiv:2212.08293. Issues 4588 and 4989 pose the two related questions. Issue 4988 concerns activated random walk. Issues 3091 and 3359 concern square-lattice decidability, and 3101 concerns avalanche mechanisms in neural recordings. No matching solution indexed to this problem was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Recomputed joint skips without assuming independence. Checked unit jumps, resets at the previous level, the flux compensation and forced failure on extreme loads.

Final reproduction in this folder used Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Local checks enumerate the embedded renewal paths through level 16, test 64 pairs of levels and verify 2,800 finite construction steps. The infinite-line argument is analytic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
