# PC-90612 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T21:55:36Z · selection. PC-90612, proposal 4738 by Huai-Ming Yu. No predecessor keyed to this number in the comparison snapshot. Examine the entanglement flux of the unitary Choi state across a split with one physical qubit on the boundary.
- 2026-12-22T21:58:39Z · outline. Cut entropy via a two-sided conditional log moment bound.
- 2026-12-22T22:00:54Z · proof. Derived the entropy derivative through the Hermitian dilation, the hub bound, an overlap estimate and a sharpness test for the local rate.
- 2026-12-22T22:03:25Z · examples. Verified Pauli projection and the commuting example with Python 3.9.6. The additional NumPy 2.3.5 test used noncommuting spectra and finite differences on Choi vectors.
- 2026-12-22T22:03:55Z · construction. First extension. Test whether extensive entropy itself can be produced on the square-root time scale.
- 2026-12-22T22:05:28Z · multiscale. Refined the order-of-growth test to an additive constant from maximal entropy by varying pulse durations.
- 2026-12-22T22:07:04Z · extension. Converted the endpoint estimates in the coefficient convention of the routing paper. Derived the two multiscale pulse bounds for Choi and product-ensemble entropy.
- 2026-12-22T22:07:56Z · pulse_checks. Checked (7) and (8) by averaging 288 matrices using NumPy 2.3.5. Compared the flag process with the full Pauli chain and tested the pair bound with rational arithmetic.
- 2026-12-22T22:09:50Z · separation. Tested the two-stage construction against the actual target. In mixed input and output bases its squared overlap decays exponentially, even for long durations.
- 2026-12-22T22:11:29Z · review. Checked rank changes, loss of trace orthogonality without projection, the Pauli flag recursion, support and coefficient conventions.
- 2026-12-22T22:11:55Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Devulapalli, arXiv:2505.16948, the routing DOI, star routing and vertex bottlenecks. The intake keyword match was the problem proposal 4738. No solution indexed to PC-90612 was located. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Pure hub terms break the unprojected trace-square estimate. Noncommuting spectral tests and a flag recursion check two sensitive steps. A mixed-basis overlap estimate rules out using the proposed entropy construction directly for the requested exchange.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Standard-library tests cover the moment estimates on sample spectra, the rate example, 800 exact pulse-pair inequalities and eight multiscale sums. Additional numerical checks in the technical record cover noncommuting states and a direct comparison of the two purity formulae with 288 small unitaries.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
