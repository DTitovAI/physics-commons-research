# PC-90589 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T23:09:04Z · selection. PC-90589. Match a scaled regular core to a validated invariant region at infinity and test the reported exponent numerically before certification.
- 2026-12-22T23:10:18Z · outline. Homology variables for the compact and exterior regions. Compare with the reported pilot.
- 2026-12-22T23:16:39Z · shooting. Two-sided pilot at three cutoffs. An eighth-degree approximate graph isolates the fast coordinate. First interval propagation used independent halo offsets of 1e-9, producing a large wrapped error in u. This was an exploratory calculation, not yet a matching test.
- 2026-12-22T23:20:41Z · matching. Use polynomial slopes in U to cancel first-order changes in the exterior residual. First validated run of the two pieces returned preconditioned face error below 0.006 and strictly oriented faces at infinity. It used a coarse interval integral. The next step is to enclose the amplitude and repeat at another subdivision.
- 2026-12-22T23:23:58Z · certified-steps. The coarse amplitude estimate did not certify the trial upper endpoint 3.00. Subtract a total derivative and an integrable exponential from the exterior integrand before bounding the remainder. The new estimate passes on the nominal and finer subdivisions. Both runs use the same arithmetic library.
- 2026-12-22T23:26:02Z · proof. Completed the shooting proof. Separate the stable coordinate from the two exit faces, then use the three matching signs and two exit signs in a single box argument. Reconstruct the common physical amplitude by integration.
- 2026-12-22T23:29:37Z · review. Compared coordinate jets and tested derivatives by a first-order series perturbation. Removing the leading h coefficient in Z failed the graph test. Rechecked the limiting normalization and the quantifiers in the existence task.
- 2026-12-22T23:29:47Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, gravothermal, Lynden-Bell and Eggleton, gas core collapse, 2.20637 and the proposal number. The keyword hit was the proposal, issue 4163. No indexed submission solving this task was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tested the two coordinate systems, independent first variations at selected points, a damaged exterior polynomial, finite and limiting face signs, and an alternate Taylor order and grid.

Final reproduction in this folder used Python 3.12.14 and python-flint 0.9.0, with the local package directory supplied explicitly to the isolated interpreter.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The interval certificate covers 1,902 steps, three preconditioned matching errors below 0.006, all exterior face signs and the amplitude integral. An internal 224-bit rerun on 2,172 steps gave the same output intervals.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
