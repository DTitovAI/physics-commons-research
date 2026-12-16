# PC-6505 · An occupied potential jump can contribute at Scott order

[The main theorem](proof.md) concerns the interacting total energy in the Lieb–Simon scaling of [PC-6505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6505). In the stated class the coefficient at order $\zeta^2$ is positive precisely when a Coulomb pole is present or the external potential jumps on a surface portion of positive area occupied on at least one side in Thomas–Fermi theory. In particular, **a bounded potential with no nucleus can produce coefficient $1/8$**. Both a confining and a bounded example are given.

The hypotheses include a positive exterior margin for the screened potential, finitely many disjoint compact Lipschitz interfaces, isolated at-most-Coulomb centres and scaled derivative bounds within the regular pieces. These are asymptotics along all allowed integer counts. At a jump, the comparison is to the leading Thomas–Fermi term and the usual formal orders for smooth densities. A literal gradient expansion evaluated on a discontinuous density may be undefined.

## Reading the argument

1. [The plane interface](interface.md) computes a two-sided excess by integrating a reflected resolvent. When both sides are occupied the cost per area is the squared jump divided by $32\pi$. The formula changes if only one side is occupied.
2. [Localization](localization.md) separates the $h$ scale of the surface from the $h^2$ scale of the Coulomb core. It compares to all-space flat steps without placing a hard wall on the interface. It bounds the density errors needed for the interacting trial state.
3. [The many-body argument](proof.md) cancels the linear electrostatic error and restores the exact particle count by shifting the chemical potential and rounding occupations with nonpositive pair correlations.

## Literature and scope

[Redd et al.](https://arxiv.org/abs/2310.03982) motivate the question about unexpected terms in the asymptotics, including exchange. [Le Doussal et al.](https://arxiv.org/abs/2311.09013) illustrate logarithmic corrections already in a smooth trap at first order in the interaction. No necessity statement for exchange, logarithms or all lower orders is claimed here.

The regular-box bounds, kinetic and interaction inequalities and hydrogenic comparison use [Solovej and Spitzer](https://arxiv.org/abs/math-ph/0208044). The Coulomb Scott contribution is classical. [Frank and Larson](https://arxiv.org/abs/1901.09771) study a related two-term hard-boundary asymptotic. The finite transmitting interface with its two traces and the resulting criterion in a fixed-number interacting model are the contributions submitted for review. [Earlier work on PC-597](https://github.com/OpenRSI-Foundation/physics-commons/issues/1736) prompted the check of the direct term. No bound from it is used.

## Verification

In this directory use Python 3.12 with the standard library.

~~~sh
python3 -B check.py
python3 -B stress.py
shasum -a 256 -c SHA256SUMS
~~~

[The spectral check](check.py) counts normal levels by Sturm oscillation in a box of half-length 80, 320 and 1280, then integrates the two tangential directions. Subtraction of the mean of two homogeneous boxes cancels the volume and the outside walls. Compare the six [outputs](checks.txt) with the plane formula. [Additional tests](stress.py) check the reflected resolvents, hydrogenic coefficient, shell powers and exact-count rounding. [Signs.lean](Signs.lean) checks scalar identities and the secant inequality. In a Lean 4.35.0 project with Mathlib run `lake env lean Signs.lean`. See the [build report](lean-report.txt) and [development record](log.md). These checks cover parts of a written proof.
