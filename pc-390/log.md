# Verification record, 10 December 2026

Checked the hypotheses of Fayad's mixing time change on the three-torus and Corollary 3 of Abdelgalil and Georgiou, version 3. The endpoint realization in that corollary allows the potential-driven wave to have the prescribed mixing period map. Density transport and the real Schrödinger equation determine its amplitude and scalar potential. The proof also constructs a stationary example with a different configuration metric.

For the free flat system, calculated the conserved mass of each half-torus, the relative entropy on grids resolving the halves, and a flux bound after a small symmetry-breaking perturbation. The example family covers every number of occupied eigenstates from two onward and all their relative phases.

Ran the [verifier](verify.py) with Python 3.12.14, SymPy 1.14.0 and NumPy 2.3.5. It verified both Schrödinger residuals symbolically on a smooth segment. The 160 aligned-grid tests used eight sets of phases, five times and four resolutions. The maximum observed entropy discrepancy was below $4.72\times10^{-16}$. These finite checks apply to the static examples. The mixing construction relies on the cited mathematical theorems. [Output](verification.json)
