# Technical development, 19 December 2026 UTC

1. Starting with the public problem, rewrote parity as a tensor product of two average-signal pairs. Checked the scope of the earlier moment argument against the case of two full-rank traceless qubit signals.
2. Introduced a split between left and right multiplication in the entropy Hessian. Spectral orientation averaging and an inverse hyperbolic tangent identity give a common split for the product.
3. Compared biased product states with a parity bias using four positive effects. A pairing of opposite signs and a Schur complement give a result with a squared output argument. Direct substitution into the entropy integral loses sharpness.
4. Explored unsymmetrized qubit trace kernels and a differential test on the two-by-two resolvent contraction. No all-order comparison from that route is used. Returned to the response bound and searched for a positive two-point lower quadrature.
5. Chose rational nodes and weights. Moved the scalar tail to degree eight and checked a degree-sixteen Bernstein expansion in each coordinate. Duality converts the relative estimate into a 0.03-bit bound. The norm criterion uses the same majorant.
6. Repeated the scalar certificate and numerical tests. A floating point matrix multiplication flag in an exploratory run led to explicit finite-output checks in the numerical harness. The rational certificate is independent of that harness. Ran the problem author's example verifier separately.

The [UTC technical selection](trace.jsonl) includes source metadata, technical notes, selected revisions and checks. Some searches, numerical exploration, drafts and program output are omitted. OpenAI Codex assisted with derivation, implementation, review and drafting.
