# Context and checks

* [PC-9796](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9796) asks for sufficient geometry and a quantitative positive-part cap at a specified ball cutoff.
* [Buaria, Pumir and Bodenschatz, 2020](https://doi.org/10.1038/s41467-020-19530-1) reports local self-attenuation. [Buaria, Lawson and Wilczek](https://arxiv.org/abs/2409.13125), especially the azimuthal representation, vortex evolution and closing discussion, identify core anti-twist and motivate quantitative estimates. Section 4 here treats deterministic initial velocities. No use is made of ensemble averages as pointwise inequalities.
* [Hamlington, Schumacher and Dahm](https://arxiv.org/abs/0801.1248), Eqs. (16)–(19), already give the leading local strain term with coefficient $-R^2/10$. Radial inversion, the mean value defect and that coefficient are background. The proposed bound is at finite cutoff, including a sharp loss for an arbitrary exceptional set, with solenoidal attainability. A condition on the determinant curvature of a horizontal stream function generates the needed sign dynamically over an explicit common interval.
* [Yu](https://arxiv.org/abs/2606.27560), Theorem 2.1 and Section 3, estimates the filtered near field by an unsigned angular defect. Here the ball integral is unfiltered. The strict comparison in Section 3 is at matched unfiltered data. No comparison across distinct filters is claimed.
* [Migdal](https://arxiv.org/abs/2105.12719) was screened during the source search and deals with confined vortex surfaces. It is not used.
* Earlier methodological connections are [PC-732](https://github.com/OpenRSI-Foundation/physics-commons/issues/2480), retaining angular cancellations before absolute values, and [PC-965](https://github.com/OpenRSI-Foundation/physics-commons/issues/665), separating direction and amplitude. The proofs here do not require those results.

## Adversarial checks

1. Freezing the axis is a spatial convention only. A moving axis generally introduces a first-order term. The extra hypotheses at the center in Section 4 remove it at time zero. A stationary observation point is essential to the stated argument.
2. An unsigned average can miss the whole effect. The reflected fields in Section 3 keep all pairwise dot products. Also, a small bad volume need not be negligible if the cutoff itself is small. The extremizers can concentrate the bad set at the center.
3. A divergence-free constraint could have prevented attainment. The prescribed radial curl derivative is realized by a smooth solenoidal vorticity and the velocity is recovered globally. Small cutoff expansions alone would not prove (1).
4. A purely local pressure computation would generally miss a harmonic term. The tested derivative annihilates it. The polynomial test independently uses the vorticity equation, without pressure.
5. A local sign cannot bound total amplification. The same example permits positive total growth. The time estimate depends on global initial Sobolev size, and says nothing about typical occurrence in a turbulent ensemble.

No earlier submission for this card was located in the project comparison. Independent checking of priority and the written proof is requested.
