# PC-12562 · Technical log

## Work record in UTC, started 22 December 2026

- 2026-12-22T23:45:25Z · selection. Aim at the loading curve in boxes in d>=2. Check an all-active high-density obstruction through prescribed settling sets and abelian routing. Compare with the exit criterion of Rolla and Tournier and the one-dimensional methods of Forien.
- 2026-12-22T23:46:39Z · outline. For a target support A disable sleep outside A. Run aggregation to A with killing. Missing any site makes the target impossible by particle count. A full fill leaves fresh stacks starting at 1_A. Couple no-loss stabilization with a torus and transfer the fixed-dormitory lower tail of Asselah, Forien and Gaudillière. Allow arbitrary boundary influx by union over possible entry counts.
- 2026-12-22T23:50:47Z · comparison. Earlier Shmalo manuscripts found in a cross-card check. Replace a strict subunit aim by a rate problem.
- 2026-12-22T23:52:53Z · initial_estimate. Separated the signed Green residual from the stationary center. Choose a range of polynomial grid sizes so the quadratic-range martingale fits into every bracket.
- 2026-12-22T23:53:30Z · scales. A layer-supported martingale estimate allows brackets of width proportional to the square of the tolerance. Median over growing polynomial grids removes the unknown good scale.
- 2026-12-22T23:54:08Z · two_tests. Use growing grids and count atypical cores in two arbitrarily large hosts at the same fixed cell size. The exceptional fraction of omitted cores can be chosen after fixing that size. This avoids any dependence on an infinite-volume convergence rate.
- 2026-12-22T23:54:24Z · test_plan. Averaging the truncation level avoids a size assumption on the free boundary.
- 2026-12-22T23:55:01Z · driven. The cell trial bound is used on a fraction of failures, not as a per-cell union on the whole host. The mass lower bound uses signed concave truncation, superharmonic boundary tents and an averaged level.
- 2026-12-22T23:58:41Z · proof. Completed the quantitative proof. Compare with preprints at fixed tolerance. Finite rational checks run by python3 -I -B check.py probe individual identities.
- 2026-12-22T23:59:15Z · review. Reviewed quantifiers, boundary cases, tail orders and prior claims separately. The tests are internal.
- 2026-12-23T00:00:24Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, activated random walk, ARW, hockey stick, and the December density manuscripts. The related submissions 4070 and 3081 address different questions. The other hits concern one-dimensional problems including a different sandpile model. No same-card match was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Removing the determinant cost fails on the test square. The review also checks the scale budget, the sign at a clipping threshold and the order of the two volume limits.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact finite tests cover determinant comparisons on a four-site square at three sleep probabilities and 5,184 signed truncations. They check steps of the proof only.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
