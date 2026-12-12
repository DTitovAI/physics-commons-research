# Scope and related work

Denis Titov · PC‑2719 · 12 December 2026

## Which lifetime?

[The question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2719) distinguishes long finite waits from a finite-height divergence at fixed forcing, box width and viscosity. [Van Kan's review](https://arxiv.org/pdf/2408.02844) discusses phase changes in anisotropic turbulence. The earlier numerical study by [van Kan, Nemoto and Alexakis](https://arxiv.org/pdf/1903.05578) and the subsequent [de Wit, van Kan and Alexakis study](https://arxiv.org/pdf/2201.00278) motivate the two switching directions. See the latter's §2 for their forcing geometry and low-energy diagnostic and §3 for the initialization, time fits and asymptote assumption. [Novotný et al.](https://arxiv.org/abs/2406.08566) investigate related multistability in another physical realization.

Here the diagnostic is a first passage of the low-mode energy, allowing a finite additional residence requirement. The drive is a specified continuous-time additive Brownian realization of horizontal white stirring. A simulation with newly drawn phases at discrete steps is not automatically identical in a very rare tail. The argument requires quiet intervals of nonzero probability and, for the positive build-up criterion, support for specified finite controls. It is essential that the exact axial shell does not have the latter property for generating low modes from rest. The paper's tiny initial perturbation is also essential. It cannot simply be set to zero and the resulting upward answer reported for turbulent starts.

## What is taken from earlier mathematics?

* [Hairer and Mattingly, Theorem 2.3 and Proposition 4.4](https://arxiv.org/pdf/math/0406087) give the planar Fourier closure and obstruction for collinear vectors or a single radius. We use their arithmetic as an optional way to read the criterion. The direct construction only needs a finite generation path.
* [Agrachev and Sarychev](https://arxiv.org/pdf/math/0507365) develop control by few modes for the periodic 2D Euler and Navier–Stokes equations. The large short translations in this work use that principle. They are not a claim to have discovered the control mechanism.
* Small-ball recurrence, energy drift estimates, Cameron–Martin shifts, relative energy and stationary counting are classical. Related mixing results for stochastic Navier–Stokes include [Albeverio, Debussche and Xu](https://arxiv.org/abs/0910.0614). We do not infer mixing of the thin layer driven only in a small horizontal subspace, or assume irreducibility in three dimensions.

## What to check here?

The proposed contribution is the height- and resolution-uniform first-passage estimate for this diagnostic, the equivalence for the all-start guarantee using one reachable low mode, the quantitative seed and extra-mode limits, and the stationary occupation tests. The last estimates apply to a specified ergodic law and distinguish a crossing average from the waiting time seen at an arbitrary clock time. The statements do not identify the upward lifetime for the generic thin-layer launch in the numerical work. A finite-time calculation cannot certify a divergent mean by failing to see a switch. No claim of literature priority is made.
