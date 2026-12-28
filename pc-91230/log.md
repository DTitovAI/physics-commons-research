# Development and internal checks

28 December 2026 UTC. Selected milestones from the technical records.

- 18:10–18:16. Retrieved the statement, the proposal and the earlier exclusion test. The test on a brightest view need not apply to a body with an affine midpoint in another direction. Initial tests changing a triangular taper did not establish a violation.
- 18:20. Split the width at a spanning transverse chord. The two side profiles are concave and admit a mixture description. The peak bounds can be tested using moments through degree three.
- 18:23–18:25. A uniform lower rational replacement for the squared target fails on some coefficients. Group the zero-extent terms tangent to the triangle and pair three other monomials. The first triangle identity test caught an erroneous coefficient in the expanded target denominator. Replaced 16 by 14 at degree two and reran the checks. The comparison uses an enclosure of the exact optimum, including its stationary point.
- The separate projection calculation and the interpolation reconstruction are recorded in [the output](check_output.txt). The rational projection computation integrates area moments by a cubic triangle rule and evaluates the shadow using a new two-dimensional convex hull. The interpolation check evaluates the polarized expressions directly over ordered placements at 9 by 5 nodes. It reconstructs the power coefficients multiplied by the positive common factor $8!4!$.

## Checks against failure

1. When an asymmetric footprint moves the center of a slice, conditioning on its transverse coordinate can reduce residual variance. Only an upper bound uses replacement by the raw variance. The lower comparison in §3 uses chord variance and the actual residual.
2. Even with affine height the trough can be oblique. Bounding only the maximum relative to vertical would leave a gap. Section 3 handles the other trough before the quartic argument.
3. The spanning chord is a genuine assumption. It ensures both the expression for the average of the endpoint heights and the normalization of the two width profiles. A longest parallel chord alone need not reach both transverse supporting lines.
4. At zero right extent, checking each polarization separately fails for the combination with a single constant left profile among three linear ones. The grouped quadratic is necessary for this certificate. Its determinant uses Descartes' rule at a positive double root, without floating-point equality.
5. The known triangle is retained as an equality test. A small rational cut gives eight vertices and exceeds the prism bound. Neither that example nor the other polygon tests establish the inequality for general bodies.

All checks are internal.
