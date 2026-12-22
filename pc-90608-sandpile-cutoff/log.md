# PC-90608 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T22:47:39Z · selection. PC-90608. Test whether the finite paths can be treated by an odometer construction and compare the stationary law with uniform additions from empty.
- 2026-12-22T22:51:01Z · outline. Proposed upper and lower mechanisms for the TV profile.
- 2026-12-22T22:55:40Z · derivation. Separated fixed-start and adaptive upper bounds via crossing. Combined them with a small extra walk batch and disjoint mass windows.
- 2026-12-22T22:57:16Z · setup. Disjoint windows, state coordinates and coupling all high levels of a physical stack to an ideal row.
- 2026-12-22T22:58:01Z · crossing. Proof of the speed comparison, ordered splicing and path counting using a fixed block length above the fixation threshold.
- 2026-12-22T22:58:51Z · proof. Full argument with boundary noise, conditional Fourier bound on signs and a least-completion comparison at two times.
- 2026-12-22T23:00:18Z · finite-tests. Enlarged the rectangle to test delayed joins, negative heights, parity completion and signed harmonic equations, with failure controls.
- 2026-12-22T23:03:04Z · review. Checked the scope against the proposal, reconstructed the sensitive steps and retained limitations and finite controls.
- 2026-12-22T23:03:30Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, stochastic sandpile, Manna model, mixing, cutoff, arXiv:2612.07571 and arXiv:2507.01572. Issues 4588 and 4989 pose the two related questions. Issue 4988 concerns activated random walk. Issues 3091 and 3359 concern square-lattice decidability, and 3101 concerns avalanche mechanisms in neural recordings. No matching solution indexed to this problem was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Retested the argument with late overtaking, with insufficient coverage for pre-routed walks, and with sign patterns for which conditioning on every start would be too strong. Rechecked the two endpoints separately.

Final reproduction in this folder used Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Local checks tested 169,877 joins, 1,800 walk-prefix trials including failed domination controls, and 2,046 exact signed harmonic systems. The limiting argument is analytic.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
