# PC-90607 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T21:35:42Z · selection. PC-90607, proposal 4485 by Huai-Ming Yu. No numbered predecessor in the public snapshot. Test ground-state simplicity uniformly up to the endpoint flux. Examine the four closest sites and exact momentum slices.
- 2026-12-22T21:36:45Z · outline. Uniform near-endpoint question and all-scale slices.
- 2026-12-22T21:42:18Z · cofactor estimate. First-return weights must distinguish near from far edges. For the small-scale range the exterior expansion loses its contraction, so use a separate circle comparison.
- 2026-12-22T21:42:18Z · exploratory walks. Finite exploratory test of edge asymmetry. No conclusion was drawn from floating-point weights or a truncated path sum. A rational tail bound follows separately.
- 2026-12-22T21:42:48Z · rational walk certificate. Ran python3 -I -B check.py in pc-90607. The upper sums and both geometric tails leave a normalized margin above 1/40.
- 2026-12-22T21:44:01Z · proof. An exterior Schur minor gives a flux-proportional gap for h at least one. A twisted-circle comparison gives the small-field wedge. General off-axis small h remains open.
- 2026-12-22T21:46:42Z · review. Audited area, singular-minor, tail, and twist conventions. A box test excludes extension of the unsigned contraction to all small scales.
- 2026-12-22T21:47:17Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Guo’s conjecture, infinite Chern band, periodic band inversion, arXiv:2610.21462 and arXiv:2605.08481. The model-specific search recovered proposal 4485. No solution submission keyed to this problem was found. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked phase conventions, the position of denominators in the exterior contraction, possible singularity of the two-corner block, the flux endpoint and a finite-box obstruction for the unsigned continuation.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The integer certificate rounds upward at each step through length 24, then includes an analytic geometric tail for all longer walks. The normalized minor margin exceeds 1/40.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
