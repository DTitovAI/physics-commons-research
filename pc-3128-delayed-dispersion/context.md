# Scope, sources and prior related work

The [PC‑3128 catalogue entry](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3128) asks about backward transition kernels for three-dimensional periodic Navier–Stokes flows, with a smooth large-scale force fixed across viscosities and a single sequence of viscosities. A law should retain nonzero spread conditional on the given flow at terminal points of positive volume. Its [machine-readable entry](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), PC-003128, also specifies a narrower Lean goal with one common smooth initial datum and Schmidt number one.

### What the example tests

* The same prescribed smooth nonzero force drives all the deterministic solutions. The advecting velocity is an exact solution of the three-dimensional equations. Its transverse part evolves by heat. Its longitudinal part is advected by the transverse part.
* The conditional transition law of the actual particle converges at almost every fixed endpoint, along a single sequence. The path-law proof gives explicit joint distributions at all earlier times, and both velocity and fixed passive-scalar dissipation checks. No inference of pointwise convergence from spatially averaged dissipation is used.
* The starts are specified separately at each viscosity. Fine-scale energy is built into these starts. The family lacks strong initial compactness and is not shown to model fully developed turbulence. The random limiting path below the release time does not solve the ODE of the smooth weak limit. We use “dispersion” in the conditional-law sense specified in the question. A claim about stochastic solutions of a single limiting rough Euler velocity would require additional hypotheses.
* The algebra in the local Lean file is auxiliary. There is no positive verdict for the scoped common-start target.

### Literature used to delimit the question

The problem lists [Gawędzki, Easy turbulence](https://arxiv.org/abs/chao-dyn/9907024), the review by [Falkovich, Gawędzki and Vergassola](https://arxiv.org/abs/cond-mat/0105199), and [Eyink and Goldenfeld, Beyond chaos](https://arxiv.org/abs/2512.24469). The latter discusses the role of singular limits and intrinsic randomness. We do not claim the broad turbulent phenomenon is settled by resolving one conditional-law limit.

[Drivas and Eyink](https://arxiv.org/abs/1606.00729) study Lagrangian fluctuation–dissipation and spontaneous stochasticity. [Ruffenach, Simonnet and Valade](https://arxiv.org/abs/2509.15683) study spontaneous stochasticity for the Armstrong–Vicol passive scalar. Advection of a passive scalar by a prescribed velocity and the particular deterministic Navier–Stokes construction here have different hypotheses. For a different backward uniqueness problem see [Lei, Yang and Yuan](https://arxiv.org/abs/2311.02429).

The [Hexagon posting by Tao, Zeng and Zhang](https://hexagonmath.org/2612.00440v1) reports anomalous dissipation with a fixed smooth start and a force of spatial Hölder regularity below one. Its abstract describes a triangular reduction and mixing pulses. We used the posting for comparison, without independently verifying its proof. The common smooth low-frequency force, varying starts, heat-tail mechanism and explicit conditional path law here are a different combination. No claim of priority over that construction or of priority for the underlying shear geometry is made.

[PC‑714 issue 642](https://github.com/OpenRSI-Foundation/physics-commons/issues/642) motivates the moment optimization in the separate shear estimates. [Issue 647](https://github.com/OpenRSI-Foundation/physics-commons/issues/647) motivates localization at the relevant scale. The [prediction corollary](transfer.md) goes in the reverse direction and records the change in hypotheses. No earlier issue is claimed to verify the present proofs.

The candidate contribution for review is the synchronized release by viscosity-dependent frequencies compensating the heat-tail exponent, its law, and the transverse-scale result. The literature check was targeted. It cannot establish novelty by itself.
