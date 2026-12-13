# PC-1656 · Entropy dissipation, variation growth and the vanishing viscosity limit

Denis Titov · Independent researcher · AI-assisted with OpenAI Codex · 13 December 2026 UTC

**Written negative result and a solvable family for mathematical review.** The [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1656) asks for stability conditions, viscosity-independent variation estimates, convergence and identification of the limit. Its proposed entropy condition by itself is insufficient even with strictly positive symmetric physical diffusion. Our example has no exponentially growing Fourier mode.

1. [Proof for two fields and a varying symmetric diffusion](proof.md). For fixed small jump data the sharp variation order at time one is $\epsilon^{-1/8}$ in the two-field example. Its $L^1$ error on that input is of order $\epsilon^{5/8}$. Adding a varying, symmetric, state-dependent coefficient on a third field preserves the lower bound.
2. [Linear classification in any finite dimension](criterion.md). Imaginary-axis contacts give an exact variation test by finite analytic block splitting. For two fields the only possible growth exponent in the stated dissipative class is $1/8$. Otherwise the variation is uniformly bounded.
3. [Nonlinear mass-coordinate family](mass.md). With overlapping waves, the limit and uniform $O(\sqrt{\epsilon t})$ error hold throughout the family. For strictly positive added entropy damping $\theta$, variation is uniformly bounded for fixed $\theta$, with sharp cost $\asymp\theta^{-1/4}$ as $\theta\downarrow0$. At zero the uniform bound fails. This family is linearly degenerate and its diffusion is generally nonsymmetric with positive symmetric part near the reference state.

**Scope.** The public PC question mentions positive semidefiniteness of the entropy dissipation. The stricter [AIM Problem 359](https://github.com/MColbrook/AIM/blob/main/problems/359-noncommuting-viscosity-limit.md) requires uniform positive definiteness of both the symmetric physical diffusion and the entropy dissipation. At $\theta=0$ the latter condition fails in the example. At $\theta>0$ the two-field linear block satisfies both conditions, with sharp dependence on the margin as shown in [Section 3 of the mass-coordinate argument](mass.md). The full nonlinear mass-coordinate example generally has nonsymmetric diffusion. The general nonlinear AIM question remains open here.

## Verification

* Run `python3 -IB check.py` with NumPy (tested with 2.3.5). [Output](check.txt) includes finite band diagnostics and a doubled-grid comparison. The frequency band is a diagnostic for a single jump. The lower bound for fixed compact data is analytic.
* Run `python3 -IB profile.py` for the [whole-pulse test](profile.txt). It uses a periodic proxy of length four without a spectral band filter. From viscosity $2^{-8}$ to $2^{-20}$ the simulated variation grows from 2.752 to 6.250 and the integrated error falls from 0.07456 to 0.0004663. The finite-interval slopes are 0.10768 and −0.60420 in inverse viscosity over the last four doublings. The proof on the line determines the asymptotic exponents.
* Run `lake env lean Viscosity.lean` with Lean 4.35.0 and the Mathlib revision recorded in [auxiliary-lean.json](auxiliary-lean.json). [Viscosity.lean](Viscosity.lean) verifies 14 auxiliary scalar statements, including a no-neutral-mode test, the polynomial residual and the cutoff identity. The Fourier estimates, PDE arguments and matrix splitting require review.
* The catalogue specifies Lean. The registered task file required authentication. There is no formal solution to the registered target here, no registered checker run and no official score. See [work log](log.md) and [technical selection](trace.jsonl).

## Relation to previous work

* [Bianchini and Bressan](https://annals.math.princeton.edu/2005/161-1/p06) treat the identity viscosity problem. [Bressan's survey](https://arxiv.org/abs/2310.16707) provides open-problem context.
* [Haspot and Jana](https://arxiv.org/abs/2512.15620) impose commutation in their uniform BV result. [The barotropic viscous limit](https://arxiv.org/abs/2401.09305) concerns a specific physical system. Our counterexample contradicts neither result.
* [Majda and Pego](https://doi.org/10.1016/0022-0396%2885%2990107-X) study stable viscosity matrices. We use the weaker semidefinite entropy requirement in the public question. In particular the slow branch lacks strictly quadratic low-frequency damping.
* [Coulombel](https://arxiv.org/abs/2201.02371) analyzes dispersive growth in discrete schemes with the same leading cubic and quartic orders. The Fourier mechanism and the exponent in such asymptotics have precedents. [Wagner](https://doi.org/10.1016/0022-0396%2887%2990188-4) is background for Eulerian and Lagrangian changes of variables. We derive the specific viscous transformation explicitly.

The proposed contributions are the combination of a physical viscosity example with a sharp fixed-datum bound, the matrix criterion and the exact nonlinear family. Priority and the scope of these claims require independent assessment.

