# Reproducing the PC-1741 bounds

1. Read [the qutrit proof](proof.md) and [the dimension-uniform argument](uniform.md). The first is independent of the second.
2. Run `python3 -B check.py` in this directory with Python 3.9 or later. This uses only the standard library and [the three integer arrays](nets.json). It enumerates supporting planes and checks the claimed radii, the budget and visibility, the ceilings in the converse and rational bounds on the asymptotic endpoints. It also spot-checks some estimates in dimensions 3 through 35. The comparisons use the elementary bounds $3.14159<\pi<3.14160$.
3. Optionally run `python3 -B demo.py` with NumPy and SciPy. The sample uses the coordinate and Fourier bases, a pivot-aligned basis, a complex equatorial example and 16 seeded unitary frames. This constructs all three effects from the same mixture and tests a second fit using a subset of the active deterministic triples. Rounding and optimizer choices can affect the diagnostics. The input array order and the signs of the binary axes are fixed.
4. Compare with [the example output](checks.txt). See [prior work and internal tests](review.md), [the work log](log.md) and [the selected technical record](trace.jsonl). File digests are in [SHA256SUMS](SHA256SUMS).

The sphere search is unnecessary for reproducing the certificate. The rounded vertices are the construction. No external solver is used to prove inclusion of the three balls. No benchmark checking program or independent expert verdict is claimed.
