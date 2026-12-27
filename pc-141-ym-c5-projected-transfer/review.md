# Internal checks and limitations

This is an internal attempt to falsify the comparison. The proof is analytic. The executable checks in [check.py](check.py) use small models with exact rational data.

## The unsuccessful projection

For the common translation average on two independent copies of a finite transfer space, take $f=(1-U)h$ and $B(n)=\sum_x|\langle f,S^n U^x f\rangle|^2$ on one periodic axis. The squared norm after the projection and $j$ simultaneous steps is $B(2j)/L$. In momentum sectors Parseval gives $B(n)=L\sum_p\langle f_p,S_p^n f_p\rangle^2$. Consequently the supremum of $B(2)/B(0)$ is the fourth power of the largest transfer norm outside momentum zero. A single nonzero character realizes the extremum by inverting $1-U$. Without the difference, just removing the vacuum, even the slowest centered zero mode can contribute. This gives no gain on the worst case. The direct test with a lower bound on a crossing density also fails to certify a common rate. Comparing the rows of a positive ground-state transformed kernel before normalization costs up to $e^{6b}$ per spatial link in SU(3) and normalizing those rows can cost another such factor. That minorization bound decays with the volume. This does not imply the true loss does so.

The single-field product in Section 4 is different. A fixed separation is taken on a lattice whose longitudinal length has already diverged. Projection consumes only the two finite transverse directions and center and charge symmetries. Gauge-invariant future words can have temporal links. A center seam away from the whole support can be used on every slice of such a word.

## Rechecking the periodic variance bound

An independent check of the second derivative in (7) uses a random sign shared by all insertions. Average the two inequalities at $s$ and $-s$. The odd terms cancel. The coefficient of $s^2$ on the left is the sum over **unordered** pairs. On the right it is half the sum of squared costs. Twice the left coefficient plus the diagonal gives the second moment. Thus neither a factor of two nor a factor equal to the number of layers is lost. For a site the middle weights meeting a patch must be included in its denominator before the relative estimate can be used.

The program verifies this contraction on a positive two-state kernel with two interacting patches coupled through a shared exterior variable. It compares direct insertion and integrated kernels at every endpoint pair for both thicknesses, including coefficients of opposite signs. It checks nonzero cross terms and the trace bound on periods 4, 6, 8. No analogue of an infinite-volume mixing assumption is programmed.

## Factor of two and the remaining stationary state

A test of the factor in (2) takes independent unbiased signs at the spatial sites. Each sign has a reversible time step with second eigenvalue $q$ in $(0,1)$. Charge conjugation in this example flips all signs. Walsh products diagonalize the step, with eigenvalue $q^k$ at degree $k$. The full gap is $-\log q$. The even translation-invariant complement has gap $-2\log q$: degree one is removed and an orbit sum of a pair survives. A product of two signs at the same transverse coordinate and different longitudinal positions has squared projected norm $1/|G|$. The factor one half in energy and the area factor before taking roots are both attained in this abstract model. The code checks all 4,095 nonconstant monomials on a 12-site section. This establishes no optimality claim specific to the Wilson action.

A different model has a single shared hidden sign with second eigenvalue $1-1/M$, and an independent fast sign of eigenvalue $3/4$. Conjugation flips only the hidden sign. The even-sector gap remains fixed, while the hidden sign freezes as $M$ diverges. The odd stationary Gram form has rank one. This is why an even-sector gap alone is not used here as a proof of direct purity. The example is outside Wilson theory. The static test is about arbitrarily large fixed supports, not just an odd one-plaquette observable.

## Limits and possible failure points

1. No use of (6) is made on the possibly widely separated transverse supports in (9). Only the composite covariance limit (8) is required on those supports. Its existence follows from a positive longitudinal transfer, and its value follows by Cesaro averaging. Replacing conditional squares by ordinary squares without justification could miss a stationary mode.
2. A complex product with a shifted conjugate has even charge parity for either parity of the original test. For an arbitrary linear combination one first splits into the two charge parities. No charge symmetry of an individual selected component is assumed.
3. The spectral bound follows at fixed transverse circumference. The estimate (10) has no area factor, which is what permits the final compactness step. The proof does not apply directly when the three spatial lengths must be equal.
4. Time-zero injectivity cannot be inferred just from finite-volume injectivity. Section 6 uses the local deleted-kernel argument in the limit. Transfer value zero and energy zero are different endpoints.
5. The actual weak-coupling trace estimate is missing. Bounds on trial states or a measurement with only a few time steps do not provide it. Formula (4) bounds a projected threshold from above and does not imply it is positive.
