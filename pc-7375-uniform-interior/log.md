# PC-7375 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T00:09:16Z · selection. Levine and Silvestri (Conjecture 2) use the coordinate floor field. Shmalo gives the weak limit under a density hypothesis. Aim for simultaneous interior density control, including scales far below the aggregate radius.
- 2026-12-23T00:10:08Z · outline. Replace the failed full-history count by a final interval. A single chosen interval need not have the original distribution.
- 2026-12-23T00:11:33Z · refinement. Derived separate costs for the last segment and for stationary deviations, choosing an auxiliary cell size from the available volume per logarithm.
- 2026-12-23T00:14:51Z · fixed cuts. Derived the uniform two-scale stationary estimate and the deterministic cut test with pre-existing sleepers. The remaining task is to keep the number of future import guesses local.
- 2026-12-23T00:15:26Z · proof. Uniform control of directional segments, transfer to a killed heat kernel, then a union over deterministic histories by index. Derived almost sure control of the floor field by a single event.
- 2026-12-23T00:16:11Z · stress test. First three-site test selected the most occupied active site. Among 23447 qualifying cuts it covered no pre-existing sleeper, so the coverage assertion failed. Change the legal order to visit low indices first. Preserve the counterexample without the jump condition.
- 2026-12-23T00:16:39Z · finite checks. Ran python3 -I -B check.py in the proof directory. The new legal order covered 403 cuts with an initial sleeper and a jump from both sites. Found mismatches outside this guarded test.
- 2026-12-23T00:18:37Z · review. Checked the original quantifiers, prior statements, endpoint cases and limits of the finite tests. Sign and exposure checks are in the internal review.
- 2026-12-23T00:19:41Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, activated random walk, ARW, aggregate, uniformity, sleeper density and the December preprints. The matches concern stationary or driven laws, mixing, the one-dimensional threshold and stochastic sandpiles. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test residual sleeping particles and the bias of the final cut. Check the opposite corners in the heat-kernel estimate, sum both entropy costs, and pass to all continuous tests on a single event.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Three-site tests of 19,683 instruction stacks found agreement on all 17,012 cuts satisfying the later-jump condition and counterexamples without it. These tests probe the replay step only. The proof gives the higher-dimensional estimates.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
