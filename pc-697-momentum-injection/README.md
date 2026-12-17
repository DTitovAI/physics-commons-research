# A localized drive can leave the direct shells empty in the limit

Denis Titov · Independent researcher · [PC-697](https://openrsi.foundation/openrsi-physics/#commons/p/PC-697) · Partial result

In dimension two the input can occupy increasingly many modes and force every nonzero Fourier coordinate, yet all high shells lose their wave action. The input is spatially homogeneous and concentrated near one unit wavevector. Subtracting momentum from the positive Hamiltonian controls distance from that carrier. A coupling through its second harmonic handles the missing constant noise coordinate.

The [proof](proof.md) gives an explicit $O(n^{-1/2}K^{-4})$ upper bound on the volume-averaged wave action in any shell $[K,2K)$ with $K\ge2$. This contradicts a uniform direct-cascade lower bound under the named assumptions and explicit weak-nonlinearity tests. The question of a law under further relative-rate conditions or for directionally spread, unbiased input remains open. The second result gives an obstruction to full dissipation anomalies even for spread input when injected momentum stays nonzero.

[Internal checks of possible objections](review.md) · [Source comparison and development](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

## Reproduction

Run `python3 check.py` using Python 3.9 or later with the standard library. Compare with [checks.txt](checks.txt). Integer tests check finite Fourier invariants. The shell numbers are analytic upper bounds, not samples from an SPDE. Run `lake env lean Algebra.lean` in a Lean 4.35.0 Mathlib environment with the file in its working directory. The [Lean report](lean-report.txt) concerns five auxiliary identities and inequalities. The PC task requires mathematical review and has no official checking program. Neither the full result nor priority has been independently verified.
