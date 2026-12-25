# Scope and internal checks for PC-14289

The proof uses the entropy and large-tree construction of Sections 2–4 shared with PC-14288. The observation, recovery argument and formula (7) concern genuine horoballs in the limiting packing. No approximation by finite-radius packings is required.

## Attempts to break the proof

- A single horoball can contain two nearby orbit sites at arbitrarily large depth. The script exhibits this failure for three depth thresholds. The extra test on the ideal point prevents the same member being used twice. Disjointness follows for any two translates by applying the inverse of one of them.
- The direction test at the origin is not rotation invariant. The observation is translated with the group element and is required only for the free subgroup. Invariance under the full group enters in the intensity calculation.
- Infinitely many small Euclidean balls could appear near the ideal boundary. The countable recovery uses compact subsets of hyperbolic space. Each intersecting member supplies a disjoint ball of fixed hyperbolic radius in a bounded enlargement. Tangencies do not join interior components.
- There is no presupposed intensity normalization. Translation gives Lebesgue measure in the foot coordinate. Dilation supplies the inverse power of diameter, and the exceptional point at infinity is absent by countability and invariance. The exponent in (7) is checked by 24 exact tail ratios.
- Inverting an upper semicontinuity statement for finite balls would leave a gap. The entropy test is applied directly to the limiting occupied set. Positive probability of any members would force positive intensity on a compact parameter box.
- For two dimensions of the boundary, the script tests an interior sample and an ideal point on 750 reduced words each. It also checks the signs of the offsets at grid edges and two strict factorial gains. The analytic ping-pong argument covers all points of the window, all word lengths and all dimensions.

The conclusion is about isometry-invariant weak Poisson factors of packings. It does not concern the density of unrestricted invariant packings. The finite tests are internal diagnostics. A mathematical review is requested.
