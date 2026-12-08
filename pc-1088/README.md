# PC-1088 · When the planar film is asymptotically optimal

For a specified family of passive Lorentz dielectrics on a perfect electric conductor, the maximum weighted broadband absorption is $C/M+o(1/M)$ as the refractive index grows proportionally to $M$. A flat absorber with a vacuum cap attains the leading coefficient. The upper bound includes arbitrary lateral patterns in the fixed cell, both incident polarizations with incoherent weights, polarization conversion and open diffraction orders. A material- and volume-dependent finite upper bound is given in equation (8) of the [proof](proof.md).

The film has fixed total thickness. The missing absorber volume per area must be $o(M^{-3})$ for the sharp asymptotic. This is a special regime with very little design freedom by volume, though there is no bound on pattern complexity. It does not solve the general optimization for an arbitrary fill fraction. For the worked example the limiting coefficient is 3.669246179815… and a separate finite bound at $M=1000$ is below 8.7% while the multiresonant proxy exceeds 99.9%. The void fraction in that deliberately extreme example is one trillionth. The discrepancy describes a gap to a proxy under extra constraints, not a refutation of the cited bounds.

The method compares the co-polar specular reflection on the positive Laplace axis to a filled slab by reciprocity and passivity. Transform convergence then controls the integrated power in a fixed real band. The measure at infinite frequency is retained. A direct planar admittance calculation gives the matching lower bound.

## Reproduction

From this directory run the first command with standard Python 3.9 or later. The second command requires NumPy.

~~~sh
python3 -I verify.py
python3 -I crosscheck.py
shasum -a 256 -c SHA256SUMS
~~~

The [exact arithmetic check](verification.txt) encloses the coefficient and verifies the finite inequalities. The [numerical comparison](crosscheck.txt) tests the reciprocity estimate on 1,600 stratified instances, verifies the transform numerically and evaluates the planar response on refined grids. These computations do not prove the claim over all patterns. That argument is in [sections 2–5](proof.md). The site assigns this question to written review.

[Work log](log.md) · [Selected execution record](trace/)

## Sources

- [Physics Commons PC-1088](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1088). The [related surface-statistics result #111](https://github.com/OpenRSI-Foundation/physics-commons/issues/111) concerns prescribed ensemble data on PC-379.
- [Collin and Giteau, PRX Energy](https://journals.aps.org/prxenergy/abstract/10.1103/1tzg-hgqx) and [their preprint](https://arxiv.org/abs/2407.19559) for the exponential comparison and the isotropic and angle-restricted factors. [Yu, Raman and Fan](https://arxiv.org/abs/1004.2902) for light trapping by nanostructures.
- [Cassier, Welters and Milton](https://arxiv.org/abs/1512.05838) for passive Maxwell analyticity and [Fan and Monk](https://arxiv.org/abs/1508.01771) for time-domain periodic grating context. The fixed-direction port estimate and comparison are derived in the proof. [Physical limits on electromagnetic response](https://arxiv.org/abs/2109.05667) provides broader background.

Denis Titov · Independent researcher · AI-assisted research using OpenAI Codex (GPT-6). Code under the [repository license](../LICENSE-APACHE-2.0.txt).
