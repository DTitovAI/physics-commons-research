# PC-91468 · Power saving for the empty-diamond remainder and cancellation with one moving cutoff (partial)

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-91468 · The constant term for an empty diamond in a square-lattice Fermi sea](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91468) · [Proposal #14289](https://github.com/OpenRSI-Foundation/physics-commons/issues/14289) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/empty-diamond-fermi-sea/blob/63b2a0c0e868cece53b5f5cf7bd2438eaa2bf0c9/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

In the original problem $R_n=O(N^{13/15}(1+\log N)^C)$ for an absolute $C$. For the sum $C_n$ of the four mixed log determinants defined in the proof, $R_n-C_n=\zeta^\prime(-2)/2-3\log(2)/4+1/(240N)+O(N^{-3})$. In the mixed differences alone replace $\log(1-y)$ by $\log(1-(1-\epsilon)y)$ and keep the other singular logarithm. The resulting sum is $O(n^{-1}\epsilon^{-7}(1+\log n)^C)$ for $n^{-1/10}\le\epsilon\le1$. This leaves the inner cutoff range as the obstruction at constant order.

## Relation to prior work

Zhang and Cui give $R_n=o(N)$ by a triangular decomposition and a Laurent limit with convex separation. I use those reductions, localize the logarithm after compression, estimate the hard endpoint by rank-one resolvent crossings, and keep the parity sum in the next-order comparison. I found no prior solution submission under this identifier in the checked records.

The constant near -0.535084614 belongs to the explicit part. Convergence of the actual remainder is open. The moving-cutoff statement concerns a deformation of the mixed terms only. Please check the window comparison, the exponent in Section 3 and the cancellation of the two types of end sites in Section 6.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.9+ with SymPy 1.14.0 and mpmath 1.3.0. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

Checks include the formal generating-function identity, the Laurent and shifted Mellin coefficients, and 224 independent log-moment crossings. Numerical mixed midpoints use the proposer intervals at radii 32 and 64. These are separate from the proof of the asymptotic bounds. The catalogue lists expert review and provides no automatic checker.
