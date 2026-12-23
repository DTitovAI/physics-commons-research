# PC-7381 · Technical log

## Work record in UTC, started 22 December 2026

- 2026-12-22T23:45:25Z · selection. Aim at cutoff in lattice balls, distinguishing total variation from separation. Test the activity criterion of Hoffman, Johnson, Junge and Meisel via local density constraints and Green functions.
- 2026-12-22T23:46:39Z · outline. Use a local bound on high terminal densities for all boundary inputs to lower-bound a weighted Green sum in a lattice ball, including sites one step from the boundary. Need a tail for random routing that works without assuming independence of the final odometer. Compare active-set coverage to total variation and look for a matching lower obstruction.
- 2026-12-22T23:50:47Z · comparison. Earlier Shmalo manuscripts found in a cross-card check. Replace a strict subunit aim by a rate problem.
- 2026-12-22T23:54:24Z · smoothing. Use a free continuation for the killed occupation to retain boundary precision. Compare arbitrary independent addition laws at a fixed horizon, including deterministic schedules.
- 2026-12-22T23:55:41Z · boundary. Compared killed occupation to its free translate by time T using the symmetric difference of two occupation intervals. Checked the boundary factor and tile count exponent.
- 2026-12-22T23:56:10Z · tests. Checked both inequalities at the bottleneck ratio. Use unconditional full occupations and conditionally independent tails separately. An inhomogeneous schedule changes the product of one-walk expectations.
- 2026-12-22T23:58:41Z · proof. Completed the quantitative proof. Compare with preprints at fixed tolerance. Finite rational checks run by python3 -I -B check.py probe individual identities.
- 2026-12-22T23:59:15Z · review. Reviewed quantifiers, boundary cases, tail orders and prior claims separately. The tests are internal.
- 2026-12-23T00:00:26Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, activated random walk, ARW, and the December mixing manuscripts. The related submissions 4070 and 3081 address different questions. The other hits concern one-dimensional problems including a different sandpile model. No same-card match was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked near-boundary starting sites, clipping before the product test, signed shifts, nonuniform input and the distinction between a stationary marginal and conditional tails.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The exact five-site tests cover the killed Green inverse, stationarity, 320 commutation tests and 625 clipped product comparisons. The asymptotic claim rests on the proof.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
