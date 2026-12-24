# Internal audit and possible points of failure

This is the submitter's internal review. It supplies no independent certification.

## Tests against overstatement

1. **Zero-energy multiplicity.** A large trial norm alone would allow all its mass at $T=1$. The conditional residual in (13) is orthogonal to the entire stationary average in ordinary Euclidean space. The argument in (14) uses equality of the two scalar projected norms. It does not identify the two Hilbert spaces.
2. **A momentum hole.** In a space of dimension 64, removing the normalized constant vector leaves each coordinate with squared projected norm $63/64$ while killing their sum. A single-translate bound cannot justify (16). The essential check is (1) applied to a linear combination before taking any high-energy projection. Reusing the same Gaussian noise across boxes would invalidate the variance addition. The disjoint supports include the connecting paths.
3. **Enlarging the grid.** The new $b^{-1/2}$ band uses a coarser spatial grid. Equation (15) also works at the older spacing by shrinking the trial at the cost of reverting to the older energy exponent. Neither result says that all microscopic momentum sets occur in the band.
4. **Meaning of the upper scale.** Even abstract multiplication by $e^{-1/\sqrt b}$ on two copies of the coarse regular representation, together with a one-dimensional stationary space, has the soft band and a positive gap for each $b$. Adding levels approaching zero gives a gapless example with the same lower band-weight property. These are logical controls only.
5. **Bounds for loops.** A pure perimeter exponential and a perimeter exponential multiplied by $\exp(-mn/b^2)$ can both satisfy the order bounds (3). They have different area rates. The proof does not supply a positive string tension or a renormalized scaling limit.

## Algebra, geometry and scales

* The Gram identity in (1) uses $G$ at the two interchanged centers plus a **common** noise in the covariance. The disjoint-support additivity uses independent coordinates **within** one such common noise. The deleted form is positive for any finite set of spatial links. We never delete a longitudinal factor at every time.
* Each full fan path for (6) has a strictly positive central length. Sorting fan pieces costs at most the sum over pairs of square roots of their length products divided by $\sqrt b$. Sorting the whole length at the second stage would lose the improvement. The long slides use (7) with axes interchanged. No surface estimate is deduced from a putative gap.
* In section 3 only the initial gauge uses long transports to one corner. In (8) the mismatch is averaged on a single edge at a time. Taking a maximum over the entire lattice inside an expectation could invalidate the estimate. Differentiation of the Gibbs weight is conditional on the exterior and hence on the whole interpolated field. Both neighboring rotations enter the same skew-adjoint generator. The second derivative cost is bounded by $C(1+R^2/b)$ in expectation. This proof does not extend the uniform cost to $R/\sqrt b\to\infty$.
* The change rotates the noise as well as the link. Without that rotation the derivative of the noisy contraction need not be the required insertion. Conditional on the original gauge field these changes are orthogonal maps of independent ambient Gaussians. In (12) the prefactor cancels against exactly $3R^3$ insertions. Choosing a net first ensures the subsequent density comparison is for fixed directions. The term $R/b$ in (11) is bounded by $1/R$ in the claimed range.
* The order is finite-cylinder positivity, fixed-coupling periodic limit, finite trial support at each coupling, then estimates for large $b$. The proof makes no transfer assertion about a component obtained by conditioning a mixed limit.

## Finite controls

[paths.py](paths.py) checks every label for $R=1,2,4,8,16,32$, lane and square disjointness, the exact changed-edge count, squared multiplicities and endpoint checks for sample full paths. At $R=32$ the 1,024 squares have 524,288 edges. [frame.py](frame.py) checks face generators with 30 noncommuting examples by finite differences, three interpolation levels in a flat transported test and 1,681 eigenvalue examples including 81 ties. [band.py](band.py) checks the shifted Gram identity in 567 rational polynomial examples, 27 finite moment controls and two failure modes. The examples test signs, scaling factors and cancellations only. They do not bound a Gibbs integral, justify the limit or certify the proof.

Recommended expert checks are the auxiliary temporal-gauge deleted kernel in section 1, the two widths in section 2.3, the half-factor in section 3.2, and the uniform-in-direction error at (12).
