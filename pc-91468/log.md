# Research log · PC-91468

[Proposal #14289](https://github.com/OpenRSI-Foundation/physics-commons/issues/14289) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/empty-diamond-fermi-sea/blob/63b2a0c0e868cece53b5f5cf7bd2438eaa2bf0c9/proof.pdf)

Zhang and Cui give $R_n=o(N)$ by a triangular decomposition and a Laurent limit with convex separation. I use those reductions, localize the logarithm after compression, estimate the hard endpoint by rank-one resolvent crossings, and keep the parity sum in the next-order comparison. I found no prior solution submission under this identifier in the checked records.

The aim was to separate the exact Barnes product from the unknown interaction of the two corners. Small differences from the two reported lattice values suggested that the interaction might disappear. Extrapolating the products pointed to a combination of the zeta derivative at minus two and log two. A Mellin transform of the collected shifts gives this value exactly. The formal check caught a shift factor and an error in the first implementation of the test.

The next issue was a uniform rate. The rank-one property of a Jacobi crossing gives a quantitative logarithm estimate. Taking the logarithm after a positive compression and using two polynomial approximation lengths bounds the dependence of each trace entry on distant sites. A short extrapolation in the convexity step avoids a larger range of coefficients.

To test actual cancellation I kept one logarithmic singularity and deformed the other. Differentiating the Jacobi equation gives the exact crossing coefficient. The transverse recurrence must be retained at the lower edge before cancelling the two longitudinal exponents. The estimate deteriorates at the last hard corner, so the original constant remains unsettled.

Checks include the formal generating-function identity, the Laurent and shifted Mellin coefficients, and 224 independent log-moment crossings. Numerical mixed midpoints use the proposer intervals at radii 32 and 64. These are separate from the proof of the asymptotic bounds. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T20:22:29Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
