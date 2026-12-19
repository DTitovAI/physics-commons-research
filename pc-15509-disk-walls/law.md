# The random law and the long-wavelength test

Use [the deterministic network and spectral interval](proof.md).

## An isotropic ergodic graph with a fixed intensity

Use the full-plane random parking measure with exclusion distance 1. It has the required separation, covering and general position, and is stationary, ergodic and isotropic by [Gloria and Penrose, Section 2.1, Proposition 2.1](https://arxiv.org/abs/1203.1140). In its Poisson construction trial points carry continuous arrival times, and accepted points are a measurable equivariant factor of the rain. Saturation bounds the covering radius by 1. One can also see this by ruling out any rational ball with strict spare clearance, since eventually a proposal would occur there.

At each original edge choose its central subdivision segment, using the endpoint of earlier arrival to settle ties. Attach independent fair coins to these edges conditional on the rain. For instance, give each proposal an independent sequence of bits and at the earlier endpoint index the incident edges by the arrival times of their other endpoints. Insert the midpoint of the chosen segment exactly on heads. The construction commutes with all spatial isometries and is a factor of the independently marked Poisson rain. It is translation mixing since events on the underlying rain can be approximated by events in bounded space-time windows. Thus the law has no fixed orientation or crystalline axes.

Let $\rho$ be the intensity of the resulting vertices. It is strictly positive and finite by covering and separation. By spatial ergodicity the empirical number per unit area tends to this deterministic constant. If a different positive density is prescribed, dilate all lengths by the same constant $\sqrt{\rho/\rho_{\rm wanted}}$ and divide all frequencies by that constant. This preserves the contrast and gap ratio.

## Counting fluctuations and structure factor

The candidate midpoints have positive finite intensity $\beta$. There is one per coarse edge, and each lies a bounded distance from its endpoints. Given the geometry before coin flips, the count $N(D)$ in a disk is a deterministic number plus the sum of independent fair bits over candidate midpoints in $D$. Thus
$$
 \operatorname{Var}N(D)\ \ge\ \beta |D|/4.
$$
More precisely, for a compactly supported test function $f$, the conditional variance term in the centered point measure tested against $f$ has expectation $\beta\int |f|^2/4$. The remaining term is the nonnegative variance of the conditional mean. Fourier transformation gives a spectral measure dominating $\beta/4$ times the flat spectrum in the Plancherel convention. In the usual intensity-normalized structure factor the floor is $\beta/(4\rho)$. This measure formulation also rules out stealthiness in the presence of any singular component. The mean forward atom is excluded.

The randomness changes the actual dielectric. For sufficiently small $h$ a candidate disk is clear of the other disks and meets just its own straight edge tube. Indeed its distance along the original edge to both endpoints is bounded below by a constant. The two incident triangles have a uniform angle bound. Adding the disk changes the dielectric on its part outside the tube. In coordinates centered at the candidate this patch is a rotation of
$$
 E=\{x:|x|\le r,\ |x_2|>w\}.
$$
It has positive area. Different patches are disjoint. The identical conditional variance argument now gives a diffuse contribution of density
$$
 \frac{\beta(K-1)^2}{4}\,{\mathbb E}_{\theta}
 |\widehat{\mathbf1_{R_\theta E}}(k)|^2
$$
to the covariance spectrum of the dielectric, with $\theta$ uniform by isotropy. Indeed integrate the squared convolution of the test function with the rotated patch over the stationary midpoint intensity measure and apply Plancherel. This contribution is bounded below near zero by continuity, uniformly in the rotation. The variance is not an effect of counting redundant labels on identical material.

## Bulk interpretation

Both whole-space operators have zero spectral projection on the common open interval in scaled squared frequency. Consequently the bulk density-of-states measure, defined by the expected local trace of the spectral projection per unit area, vanishes there for each polarization. Changing to positive frequency preserves the exclusion. In particular the proof does not rely on finite-box transmission, a finite discretization or an assumption about absence of rare localized modes.
