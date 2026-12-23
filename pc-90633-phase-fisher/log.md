# PC-90633 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T05:43:59Z · approach. Catalog and issue texts, proposal 5033. No previous entry on this card in the initial comparison. Read Huang, Lami and Wilde, conclusion. Replace an unbounded photon cutoff in the circuit by a tangent at each occupied row.
- 2026-12-23T05:44:46Z · one-call derivation. Represent the derivative by a vector at one point. A real row can be exactly perpendicular without a differentiable optimal dilation. Compact grid via bounded score.
- 2026-12-23T05:47:25Z · finite program. Schur complement eliminates bilinearity. Test the dual factors of two at two photon levels.
- 2026-12-23T05:47:51Z · exact cutoff idea. The logarithmic bound uses rowwise dyadic masks. An affine price could certify the infinite tail with a strict growing margin.
- 2026-12-23T05:48:13Z · minimax and gap. Avoid differentiating the optimized value at zero weights. Use the uniform Fisher deficit and a higher energy finite probe.
- 2026-12-23T05:48:55Z · first proof sections. Defined the finite program and the composable bound. Tested the logical case of empty occupations by retaining the entire input tangent in VU.
- 2026-12-23T05:49:36Z · proof. Complete derivation including logarithmic certificate bound, explicit positive gap, exact cutoff, finite program and error estimate.
- 2026-12-23T05:50:05Z · explicit small head. Test the infinite tail logic with an independent closed-form two-level certificate. First crude estimate at q=1/16 was inconclusive.
- 2026-12-23T05:50:24Z · closed-form witness. Finite matrices of arbitrary size suffice for the two-level converse. Filled in the norm constants.
- 2026-12-23T05:51:44Z · exact comparisons. Ran python3 -I -B pc-90633/check.py. Checked SLD, primal, and dual with gaps in the number support. Included a wrong cross block and sequential tests.
- 2026-12-23T05:54:19Z · pilot design. Revisited the verification request in proposal 5033. Supplied a single parameter-independent sequence of probes and measurements by a uniform score derivative bound.
- 2026-12-23T05:55:54Z · review. Compared with finite-spin one-use theory, unrestricted phase sensing and energy-constrained discrimination. Rechecked the cancellation and minimax by support lifting and separation.
- 2026-12-23T05:56:41Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, phase diffusion, bosonic dephasing, Fisher information, and the phase sensing and spin papers. Issue 5033 states the problem. The nearby loss and dephasing proposal 5031 concerns communication. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Include a derivative from the previous call. Test a law with very small weights or gaps. Preserve head costs against nonorthogonal high-number vectors. Verify a strict gap at every finite energy and avoid prior knowledge of the variance in the measurement scheme.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Rational checks compare 45 one-call instances, 27 sequential controls and 16 head certificates and include a failing extension with an incorrect cross block.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
