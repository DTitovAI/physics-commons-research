# PC-90603 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T20:40:52Z · selection. Checked PC-90603, proposal 4479, arXiv:2603.13610, §§1-3 and 5 in the retrieved text. Target is only Conjecture 10(i). Test height increments from flat integer occupancy for the upper bound and alternating occupancy for the lower bound. The open step is a half-line input estimate from a critical initial law. Compare its limiting tail by spatial averaging.
- 2026-12-22T20:41:55Z · outline. Use a deterministic initial profile twice, rather than guessing a single stationary profile. Possible gap: weak tail convergence alone need not give a uniform bound on prefixes. Test by a fixed spatial block followed by a growing block.
- 2026-12-22T20:45:46Z · finite. Check the height contact map, its reflection, the range of the baseline reduction, and min-max ties. Compare block bounds to rational finite stationary solves via discrete uniformization.
- 2026-12-22T20:46:14Z · bridge. The input inequality goes the wrong way for the lower bound. Recover equality via spatial averages below the critical density. Restrict the height comparison to a finite interval. Exact finite checks passed.
- 2026-12-22T20:47:04Z · one-sided lemmas. Checked effective floor at the critical rate in BS v2 p.6. Used a log-marginal identity and projection of adjacent-swap defects to identify binary limits, then decreasing evolution under reduced input.
- 2026-12-22T20:47:27Z · proof. Alternating starts transfer in a finite prefix. Subtraction of a constant is used only on a half-line. The upper maximum uses L1 input counts, and the end-point capacities zero are included.
- 2026-12-22T20:52:22Z · review. Re-derived the block comparison with stationary maximum and minimum potentials. Tested moving expectation inside the extrema and found a singleton counterexample. Checked the cited arXiv text, version 2, at the source URL.
- 2026-12-22T20:54:04Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, multi-floor TASEP, Baryshnikov, Stolyar, limiting stationary flux, max–min current, Conjecture 10 and arXiv:2603.13610. A search for TASEP also finds [the single slow bond question](https://github.com/OpenRSI-Foundation/physics-commons/issues/4168), which has a different process and target. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Zero capacity is used only in the upper comparison. The exit obstructs exact baseline subtraction on a finite interval. A shortest ordered sequence of rings controls the distance over which that obstruction can propagate. The review gives a second derivation of the block inequality and a counterexample to exchanging a minimum with expectation.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

446,863 ordered height comparisons, 175,251 pairs of monotone lists and 148 exact block comparisons in 20 finite parameter cases passed. The block tests use rational stationarity and discrete uniformization. Only the displayed endpoints of the numerical intervals are rounded.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
