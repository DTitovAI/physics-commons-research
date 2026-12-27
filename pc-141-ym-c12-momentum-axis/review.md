# Adversarial checks and limits

This is an internal review. The proof is analytic.

## Degeneracy and low frequencies

A bound on separate vectors is inadequate. With transfer losses $1,\delta$ in two orthogonal directions, the ratio for the inverse fourth power is below two on either $e_1\pm\delta^2e_2$. The difference has ratio $\delta^{-4}$. One can shrink both losses by a common factor to avoid a zero transfer eigenvalue. In §3 the contradiction uses the supremum over joint support and one fixed cylinder of positive weight. It involves no inversion of a trial Gram matrix.

The lower bound tolerates a massless limit. For an explicit test take the centered massless Gaussian field on the four-dimensional unit lattice with covariance multiplier
$$
 \left(4\sum_{j=0}^3\sin^2(p_j/2)\right)^{-1}.
$$
This is integrable. It is the zero-mass limit of the massive Gaussian fields after the infinite-volume limit. Site and diagonal reflections follow on reflection-symmetric free boxes by conditioning on the plane, since no nearest-neighbor edge crosses it strictly. Bond reflection follows by expanding the factor $\exp(xy)$ on each crossing. For positive mass the free-box covariance converges locally to the Fourier resolvent, for instance by the uniformly summable random-walk series with holding at the boundary and killing from the mass. Take limits of bounded continuous tests. Mixing follows by Fourier decay and Gaussianity. The one-field energy satisfies $\cosh E=1+2\sum_{j=1}^3\sin^2(p_j/2)$ by the scalar second-order difference equation away from time zero. Its support reaches zero. Thus the powers of small momentum in the comparison cannot in general be improved to a positive constant using only the reflection and mixing inputs.

For a check on the diagonal hypothesis, take independent copies of the three-dimensional massless field on the planes of constant $x_1$. Integrability and mixing persist. Axial positivity along direction 1 follows by independence, and in other directions by products. The one-field spectrum now has arbitrary $p_1$ at arbitrarily small energy. No axial-only version of (1) holds in this larger class. Neither example is a claim about Wilson theory.

## Time and space checks

* Merely placing the middle diagonal cut at distance $k$ can cut through a cylinder of width $w$. The extra $w+1$ is fixed before taking the limit and leaves a strictly positive power of the transfer in every mixed term.
* In (5) using two independent suprema would lose the common spectral point. Both multipliers commute in one axial space after the reflection. The reversed estimate uses the same law and the same diagonal reflection.
* A support point can have zero spectral mass as a singleton. The proof uses a fixed open interval at $s$ and an actual cylinder on that interval. The trial can depend on $s$ and the state. It stays fixed as the filter order tends to infinity. The rounding in §5 is on the lag of the squared norm.
* Polynomial truncation can introduce signs. The argument uses variation for the truncated measure, positivity for the exact one, and a Poisson bound for the absolute value. Its normalization $5(1+r)/(1-r)$ may be large. Taking roots at fixed nonzero displacement removes it. The case of zero displacement is separate.
* Simply projecting onto direction 1 would lose $p_2,p_3$. The estimate in variation before applying (9) allows the comparison within the same transverse section, even if the transverse measure is singular.
* Mixing is used on each fixed pair of observables before any approximation of support. Products of weak limits have not been taken. Sums of support points do not give multiplicities or spectral densities.

## External dependencies

The two mathematical inputs for the phase selection and the additional input for the polynomial range are specified in [the proof](proof.md). The support comparisons (1)–(3) can also be read directly with the stated abstract positivity, symmetry and mixing hypotheses. The conditional application of the earlier exponential upper estimate is separate. No new verification of an external formal construction is claimed.

The [test program](check.py) checks the polynomial identities, endpoints, constants, shifts, binomial expansion and numerical examples. It cannot certify a Gibbs-state argument, reflection positivity or infinite-volume spectral support.

## Reconstructing the circle step

I also checked the logarithmic inequality in (9) by factoring $Q$. For a zero $a$ on or outside the unit disk, the Poisson average of $\log|e^{iu}-a|$ from $z$ equals $\log|z-a|$, using the integrable boundary limit for $|a|=1$. For an interior zero it equals $\log|1-\bar a z|$. This follows from the Taylor series of the logarithm and equality of the two boundary moduli. In the latter case the difference of the squared moduli is $(1-|a|^2)(1-|z|^2)\ge0$. Adding all factors with multiplicity gives the required inequality, with the correct direction even for interior zeros. For the radius estimate the comparison polynomial $Q(z)=z^{2M}$ attains the factor $r^{2M}$. Omitting the factor of two in the degree of a Laurent polynomial would make that comparison fail.
