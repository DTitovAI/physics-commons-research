# Internal review · PC-3961

## The target and the most serious tests

The test uses the amplitude of the leading Gaussian and the spatial error of the smooth-filament expansion. It even permits a freely chosen moving axis. The question concerns the core near the vertex. Descriptions only outside an excised corner or with a different order-one core are separate questions.

1. **Could a moving axis avoid the vertex?** The crossing need never be the original vertex. For fixed nearby points on opposite arms, their continuations remain on opposite sides, and a local arc through the neighborhood crosses. A sequence of crossings at distances many times the diffusive width is allowed. Section 4 shows that the linear field on such a sequence tends to zero, and (6) controls the true field there. A single test at the original vertex would miss this case.
2. **Does the normalization depend on notation in a source?** The statement uses circulation times the vector arclength measure. Integration of the three-dimensional heat kernel along a complete line gives $(4\pi h^2)^{-1}$ on its axis. The dimensionless comparison divides by exactly that value with the same flux. At an opening of $\pi$ the rays have the same oriented tangent, the two halves make that line and the strict deficit vanishes. At a right angle the analytic upper bound on the linear ratio is $\sqrt{1/2+1/\pi}<0.905$. The nonlinear estimate adds a term controlled by the circulation-to-viscosity ratio.
3. **Independent shape check.** For the unit square and a point $(zh,zh,0)$ on the diagonal, opposite sides contribute with opposite signs. The normalized linear magnitude is
$$
 \sqrt2\,|e^{-z^2/4}-e^{-(1/h-z)^2/4}|\,
 \frac{\operatorname{erf}((1/h-z)/2)+\operatorname{erf}(z/2)}{2}.
$$
[The square check](crosscheck.py) samples this exact expression near one vertex. [The ray check](check.py) also integrates the semi-infinite Gaussian on a large finite interval by quadrature. These numerical tests do not certify a continuum supremum. The bound for all openings follows analytically from (10).
4. **Area zero and odd corrections.** A deficit at a plane alone would give no spatial $L^2$ contradiction. The scaled gradient of the heat term is bounded uniformly. The nonlinear term needs only a uniform sup bound. The resulting slab contains a three-dimensional patch. The Jacobian bound is applied before pairing angular values. This prevents a curvature-dependent volume density from invalidating the cancellation.
5. **Limits at small time.** In (8) the exponent $1/4$ comes from the spatial weight, and the convolution of the weighted source costs time power $-5/8$ near zero. This is integrable. In (7) the far velocity shell sum decays geometrically with exponent $1/2$. No comparison in total variation between nearby unsmoothed measures is used. The profile is the nonlinear ray solution for fixed small signed circulation relative to viscosity. It is generally different from the linear heat field.

## Limit of the claim

The negative answer uses the small Morrey class of the source and the local meaning of a deformed Oseen expansion. There is a pointwise obstruction even for axes without a regular tube. A normal-coordinate error as in the source is tested wherever a regular tube contains a fixed fraction of a diffusive width through the crossing. The new two-ray profile supplies a positive local description. The result does not preclude other notions of weak geometric tracking or say that the binormal equation itself has no continuation. This is internal analysis, pending expert review.
