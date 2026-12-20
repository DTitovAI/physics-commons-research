# Weak filtering with ordinary viscosity

Denis Titov, Independent researcher. [PC-13299](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13299) · [complete argument for the stated range](proof.md) · [internal checks and attribution](review.md).

A prepared equation on the square torus has an invariant finite-dimensional Lipschitz graph with exponential tracking when $1/4<\delta<1/2$. The preparation agrees with the original flow on an absorbing invariant set. A stationary lift deals with the $L^2$ force and a simultaneous Fourier cut controls the two input positions in the filtered nonlinearity. The proof also gives a log-damped variant and exhibits a shear blocking the same estimate at and below the pure endpoint. This is a partial answer.

For finite consistency tests run **python3 -B check.py** here with assertions enabled, using the standard library (tested with Python 3.9.6). Compare to [checks.txt](checks.txt). Use **shasum -a 256 -c SHA256SUMS** for integrity. The script checks sample lattice counts, a family of shear pairs, and an energy cancellation. It is not an official verifier. This problem calls for expert mathematical evaluation.

[Work log](log.md) · [selected technical record](trace.jsonl). The manifest identifies the current files.
