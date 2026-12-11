# Boundary screening and the spectral gap on a square quantum lattice

The [manuscript](proof.md) gives finite sufficient tests for the two properties requested by the [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7064). Its coupled three-label example has noncommuting perpendicular interactions, exact screening across two layers and an open-region spectral gap at least 1/2 in the chosen units. A separate crossed-chain family gives a necessary and sufficient criterion for screening an entire growing region. The registered Lean goal covers a broader class of tensors.

Run `python -B verify.py` with Python 3 and NumPy. Integer and rational arithmetic check the local contractions, matrix elements and analytical bounds. Floating-point diagonalization and direct partial traces serve as checks on small examples. Expected output is in [verification.json](verification.json). Different linear algebra libraries can give slightly different residuals.

In a Lean 4.35.0 Mathlib environment, run `lake env lean /path/to/Boundary.lean`. The [source](Boundary.lean) contains three auxiliary lemmas. [lean-check.json](lean-check.json) records the toolchain, Mathlib revision and outcome. The region-size-independent theorems are proved in the manuscript.
