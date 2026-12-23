# PC-1384 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T12:30:42Z · specification. Read PC-1384 and issue 3046. Target deterministic compression of the thermal kernel by a positive tilted moment rule, followed by an explicit finite system-operator evaluation and a trace-distance certificate. Test both channels active in a genuinely interacting impurity. See the linked problem for the full specification.
- 2026-12-23T12:32:05Z · derivation. The marked-line estimate in Qingyun Qian #3046 controls the change in the normalized state. Center imaginary time and apply polynomial compression to S=J/(2 cosh(beta E/2)), so the integrand becomes entire. X=P E P, constants B. Splitting k=i+j or n-1+1+n-1 gives B*X^k B through 2n-1. For any unit vectors in the channels, the remainder has total variation bounded by ||M0|| per measure. In the marked endpoints pair use a singular-value decomposition of the matrix difference to charge its nuclear norm instead of summing entries. Positive compression gives the trace norm remainder directly with Tr M0. The first cost idea (diagonalize X) can avoid root and weight certification by changing the Gram matrix on the quotient to G times an even cosh polynomial evaluated on X. Exterior traces and the adjoints of wedge maps are then rational.
- 2026-12-23T12:32:42Z · diagnostics. Initial 3-mode rational implementation. Coupled both spins to cosh(x/2) dx / 2 and used U=4. Interval [0.13098443522,0.13137506508] separates from Taylor 0.15652142 and share of truncated weights 0.11142345. Test tightening with four modes and independent orthonormal computation.
- 2026-12-23T12:33:15Z · diagnostics. Cross-check in a Euclidean orbital basis with independent Slater signs from bit tuples and Legendre nodes. This computation is floating point. During an exploratory four-mode extension the old 12 norm budget had no proof at that size. Replaced it for both sizes by 14 and increased the exponential degree to 92. Only the rational routine is used for enclosures.
- 2026-12-23T12:34:29Z · derivation. Replacing the centered Taylor interpolant by interpolation at the 2n Chebyshev roots improves the envelope by 2^(1-2n), without evaluating any Chebyshev roots. The same rational finite realization now gives a certified distance below 1e-8. Fitting the cosh polynomial introduces a separate positive loss bounded by exp(2b) times b^(2q+2)/(2q+2)!.
- 2026-12-23T12:35:14Z · proof. Derived operator construction, positive realization in a nonorthogonal metric, end-to-end cost with rational tilted moments, sharp separation for two moving spins, and limitations of the fixed-parameter claim.
- 2026-12-23T12:41:21Z · review. Tested null Gram directions with noncommuting matrix weights. Reviewed the endpoint orientations, the singular-value channel estimate, metric-dependent adjoints, complexity and the distinction between an all-order state and expansion of a ratio. Checked against #3046 and the real-time quadrature literature.
- 2026-12-23T12:41:56Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.
- 2026-12-23T12:44:25Z · review. Cross-comparison with our earlier cavity problem PC-14393, issue 5477, found the same block Krylov moment identity in its optional extension. Credited it explicitly and separated that common step from the thermal construction.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, fermionic reservoirs, mean-force Gibbs states, thermal quadrature and the source identifiers. The relevant prior is #3046. Other matches concern dynamics, bosonic reservoirs or variational principles. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test a rank-deficient block with noncommuting weights, the adjoint in a nonorthogonal metric, both contraction orientations, and the cost of computing the finite trace. Separate the continuum interval from a normalized Taylor polynomial and a ratio of truncated weights.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The exact checks cover a singular moment array with noncommuting weights, two bath sizes and two second-order baselines. A separate floating-point check uses orthonormal orbitals.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
