# Physics Commons research materials

Denis Titov (DTitovAI), independent researcher. Each folder contains a research result for an existing Physics Commons problem, its derivation, a research log, verification code, and the outputs used in the submission. The codes are provided by the contributor. PC-75, PC-77, PC-191, PC-327, PC-363, PC-369, PC-380, PC-428 and PC-485 use expert review. PC-118, PC-127, PC-220, PC-466 and PC-549 also use expert review. PC-279 includes a four-setting upper-bound proof and an official lower-bound witness. PC-706 has a Lean target for the full problem. Its finite-interval certificate and the official verifier output are included separately. Problem 26 includes an official packing witness and a separate proof of local optimality.

| Problem | Research result |
|---|---|
| [Problem 6](problem-6/README.md) | Up to nine independent inputs cannot improve the five-qubit face-state threshold. The nine-input boundary tensor splits into two wheels. |
| [PC-2225](pc-2225/README.md) | A pure state can thermalize on every window of a prescribed size while a macroscopic density has two peaks. An initial charge criterion determines concentration on a spin ring. |
| [PC-3086](pc-3086/README.md) | At each positive temperature a local spin commutator forces exponential cone speed at least two in an impenetrable gas with quadratic dispersion. |
| [Problem 4](problem-4/README.md) | Weight three is impossible on the cubic lattice. At least two more qubits than modes are necessary per periodic cell. A checked two-mode example attains both minima for that cell. |
| [PC-5157](pc-5157/README.md) | Volume-independent Floquet–Magnus bounds for local observables of driven Markovian lattices even when the truncation loses positivity. |
| [PC-1067](pc-1067/README.md) | Local charge equilibration in every observation window of a constrained hopping ring, with sharp rate examples. |
| [Problem 26](problem-26/README.md) | Strict local optimality of the density 4000/4671 tetrahedron crystal for each finite supercell, with free rotations and variable periods. |
| [PC-75](pc-75/README.md) | Sharp inertia fractions and reconstruction from one or two single-donor pulsar glitches in a linear reservoir model. |
| [PC-77](pc-77/README.md) | Sharp interglitch secular-curvature bounds from four irregular phase windows with a positive recovery spectrum. |
| [PC-118](pc-118/README.md) | Sharp downward variation from finite BAO distances, with calibration and single-redshift robustness tests on DESI DR2. |
| [PC-127](pc-127/README.md) | Sharp worst-shape matched-circle detection probability for a flat three-torus under directional and radial incompleteness. |
| [PC-191](pc-191/README.md) | Identical finite spacelike constraints permit unbounded central Breit pressure, with explicit bounds at finite resolution. |
| [PC-220](pc-220/README.md) | Minimum hidden mixing dimension and minimum worst-flavor deficit from three normalized zero-distance appearances. |
| [PC-250](pc-250/README.md) | Analytic one-way BB84 key-threshold lower bound of 13.115101…% and an official finite-block certificate at 13.005%. |
| [PC-279](pc-279/README.md) | Sharp four-setting Grothendieck bound with unrestricted Bob settings, its equality cases and exact thresholds for centered quartets. |
| [PC-327](pc-327/README.md) | Exact relaxation of a common density, spectator dipole and exchange observable in matched Abelian and non-Abelian local random circuits. |
| [PC-363](pc-363/README.md) | A strictly positive energy truncation error for every finite particle–hole cap in the static point-impurity model, with explicit certified floors at unitarity. |
| [PC-369](pc-369/README.md) | Sharp finite-gate bounds on irreversible molecular loss and two indistinguishable models for six RbCs measurements. |
| [PC-380](pc-380/README.md) | A necessary local filling condition for a complete Maxwell gap and a stationary bounded-pore, four-coordinated variable-strut counterexample. |
| [PC-428](pc-428/README.md) | Minimum number of wave numbers that distinguish two mobile carrier fluids from a dispersive optical phonon and a carrier using complete longitudinal spectra. |
| [PC-466](pc-466/README.md) | Independent-release constraints across burst sizes, with certified brackets from the 81 K photocathode data. |
| [PC-485](pc-485/README.md) | Finite-lag recovery of independent two-state relaxation rates and an exact fourth-order compatibility test for resistance noise. |
| [PC-549](pc-549/README.md) | Sharp fraction of domains requiring three or more phase offsets from two calibrated twist-bend nematic harmonics. |
| [PC-651](pc-651/README.md) | Heat-bath gap comparison for two symmetrically coupled spins, with all-strength bond monotonicity on heterogeneous books of triangles and other exterior graphs. |
| [PC-706](pc-706/README.md) | The least period of Wright’s slowly oscillating cycle has positive first derivative and second derivative greater than 4/5 throughout π/2 < α ≤ 3.5. |
| [PC-1610](pc-1610/README.md) | Strictly smaller two-electron Lieb–Oxford supremum for spherically nonincreasing densities and an improved certified lower bound for the unrestricted problem. |
| [PC-5024](pc-5024/README.md) | Seven-cell photonic relaxation gap of at least 204,273 ppm on a material interval and at least 37,001 ppm across the full permitted material range. |
| [PC-5094](pc-5094/README.md) | Smooth ambient rigidity throughout the regular four-dimensional vacuum rotating Nariai branch. |
| [Problem 75, Virasoro gap](problem-75-virasoro/README.md) | Unrestricted scalar gap below 0.04 at central charge 1.003 and below 0.08 throughout [1.0029, 1.0031]. |
| [Problem 20, planar permanental dominance](problem-20-exact/README.md) | Exact sextic values and all equality configurations for three sharp margins of order five, with a uniform classification for an interpolating family. |
| [Problem 98, stacked orthogonal dimers](problem-98-sparse-dimers/README.md) | Target-coupling stability for all connected triplet components of size at most seven and a bound of 0.611885758159 on positive proofs confined to planes or columns. |

Each folder gives its own reproduction commands. The rational certificate for PC-363 uses Python's standard library. The numerical checks use NumPy and SciPy. The PC-706 certificate also uses Arb via python-flint.

## Credit and licenses

Copyright 2026 Denis Titov. Scientific text and original data in this repository are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python programs are licensed under the [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0). The scientific sources remain subject to their original licenses. The proofs and code were developed with OpenAI Codex (GPT-6); each submission identifies the tools used.
