# Fixed points at prescribed mass, from flat disks to static relativistic bodies

[PC-2452](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2452) · Proposed full written answer for the ansatz classes requested. Mathematical and literature review requested.

## How to read the proof

1. [Theorem D](disk.md) gives a planar Newtonian fixed point for every mass and negative energy cutoff in the indicated family, including a true angular cutoff and k = 0. The paper's Figure 1 parameters are covered in the continuum. The proof uses a convex class of decreasing disks, bounds at the inner and outer radii, compactness in area measure and a regularity upgrade. No convergence of the planar iteration is claimed.
2. [Theorem S](sphere.md) proves convergence, in a weighted norm and in mass, of the original mass-preserving spherical Newtonian update for isotropic and angular-power profiles whenever the indicated velocity integral exponent is below five. An exact change of normalization allows a variational argument.
3. [Theorem R](metric.md) gives a weak-field spherical construction and local geometric convergence of a static, Komar-normalized metric update with a genuinely nonspherical branch. It uses Theorem S for the Newtonian seed. The third part requires particular scrutiny of the lapse derivative, spectral gap, function spaces and residual equations.

The question asks for explicit classes, spaces and maps. No existence statement for every nonnegative profile is possible, since even the zero profile makes normalization undefined. The results leave open strong-field or rapidly rotating configurations, convergence from large relativistic perturbations, and dynamical stability of the states. Convergence here is convergence of iterations, not time evolution.

## Context and credit

* [Ames and Andréasson, §3.1](https://arxiv.org/abs/2310.00776) discuss the numerical strategy and its fixed-point questions. The broader goal of very nonspherical states is distinct from the explicit class requirement on this card.
* [Andréasson and Rein, §4 Remark (b)](https://arxiv.org/abs/1406.7163) describe the low-exponent disk question. [Rein](https://arxiv.org/abs/math-ph/9810013) treats earlier existence and stability results. Theorem D covers the low nonnegative exponents with an angular factor that vanishes beyond finite angular momentum.
* [Andréasson, Kunze and Rein](https://arxiv.org/abs/2412.01544) prove spherical fixed-point existence for a normalized isotropic range. [Danilo Hernandez, #601](https://github.com/OpenRSI-Foundation/physics-commons/issues/601) gives spherical examples and a Kalnajs disk with variations. Ordinary existence of spherical polytropes and the fact that a steady state can be renormalized are prior knowledge. Theorem S addresses convergence of the specified iteration. Compare the related Dirichlet normalization strategy of [Olson, Shukla, Simpson and Spirn, Theorems 1.1–1.2](https://arxiv.org/abs/1411.4153) for a different elliptic equation.
* [Andréasson, Kunze and Rein](https://arxiv.org/abs/1006.1225) already constructed axially symmetric static states. Theorem R builds on their reduction. The trial Komar denominator changes the linearized map. We study the actual iteration for a profile fixed in infinity-normalized coordinates.

## Reproduction and limits

Read the three mathematical arguments above. Run `python3 -IB check.py` with NumPy (tested with 2.3.5). [Sample run](checks.txt). Floating-point diagnostics may vary slightly with the library. The disk code subtracts the density at the evaluation point, integrates the remaining circular kernel by the arithmetic-geometric mean, and adds back the known uniform disk potential by angular quadrature. At the Newtonian seed it compares the projected radial spectrum and the first two nonradial degrees using the spherical harmonic kernel. The near-unit translation eigenvalue is a control for the imposed symmetry. These calculations do not certify the theorems or a relativistic parameter radius.

Run `lake env lean Estimates.lean` with the versions in [lean-report.json](lean-report.json) for seven auxiliary estimates and algebraic identities. The official target requires a full Lean proof of the particular disk milestone. No official Solution.lean or verdict is claimed. Run `python3 -IB replay.py` to verify the recorded file history. [Work log](log.md).
