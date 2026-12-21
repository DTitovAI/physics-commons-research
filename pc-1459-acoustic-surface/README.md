# PC-1459 · Acoustic lattice mutual information

Read the [proof](proof.md) and [scope and internal review](review.md). This is a partial result for expert evaluation. No checking program is specified on the problem card.

Run `python3 -B check.py` from this directory with Python 3.9 or newer, assertions enabled, standard library only. Compare to [check.txt](check.txt).

The script uses a massive anisotropic two-by-two-by-two torus for finite matrix tests. It computes entropies by symplectic eigenvalues and independently integrates the log determinants. It checks the clipping inequalities and crossing sums, compares 120 terms of the clipped power series, and tests the dimension inequalities in Section 6. Floating-point comparisons have explicit tolerances. The proof uses none of the numerical approximations.

[Technical log](log.md) · [Selected records](trace.jsonl) · [Checksums](SHA256SUMS)
