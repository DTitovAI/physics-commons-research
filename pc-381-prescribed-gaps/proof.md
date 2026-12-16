# Prescribing finitely many distinct common gaps in a planar random network

## 1. Claim and conventions

Let $w_1,\ldots,w_m$ be any finite nonempty list of **distinct positive frequencies**. Prescribe any open neighborhood of each. With wave speed in vacuum set to one, there exists **one** random dielectric field on the plane with the following properties.

* Its values are $1,M$ for one finite $M>1$. Both phases have strictly positive fractions. The high phase is connected by links of positive thickness, with bounded distances to it.
* Its law is stationary, translation mixing and isotropic. The centered permittivity has exponentially decaying covariance and an absolutely continuous diffraction measure whose density at zero is strictly positive. In particular the field is disordered, with no Bragg peaks away from forward scattering, and is not hyperuniform in volume fraction.
* Almost surely each $w_i$ belongs to a bounded open component of the positive frequency complement of the **union** of the TE and TM spectra in frequency. The components are distinct and each lies inside its prescribed neighborhood. There is a deterministic open subinterval about each $w_i$ free of both spectra.

The operators are $-\mathrm{div}(\varepsilon^{-1}\nabla)$ on ordinary $L^2$ and $-\varepsilon^{-1}\Delta$ on $L^2(\varepsilon\,dx)$, defined by closed forms on $H^1$. Conjugation by $\sqrt\varepsilon$ gives the symmetric TM representation on ordinary $L^2$. Spectral parameters for these operators are squared frequencies. A positive-mean field always has the trivial forward atom before centering. If that atom were forbidden too, no positive two-phase stationary field could qualify.

This is a qualitative finite-contrast construction. The contrast, dimensions and gap widths may depend on the entire list and the neighborhoods. There is no claim about low contrast, uniform fractional bandwidth, trivalence or a stealthy generating process.

## 2. Cells, scales and an infinite-volume test

Use **any** locally finite set with separation at least 1 and covering radius at most 2. Each closed Voronoi cell $C$, in coordinates centered at its site, satisfies

$$
 B_{1/2}\subset C\subset \overline B_2.
$$

Choose smaller bounded disjoint windows with positive lower endpoints and closures inside the given neighborhoods. In squared-frequency coordinates put $s_i=w_i^2$ and choose two additional positive numbers $p_i^-<s_i<p_i^+$ strictly inside each squared window. Call these markers. Let $F$ contain all $3m$ numbers. Each cell receives one small assembly for **each** member of $F$, in a common orthogonal frame that may vary arbitrarily by cell. The centers are distinct fixed nonzero vectors in $B_{1/4}$, with disjoint closed surrounding balls of some fixed radius $b>0$ inside $B_{1/3}$ avoiding the origin. An assembly consists of a main inclusion and a satellite, together of shape $\delta\Omega_j$ about its center. Here $j\in F$ and all templates are fixed before $\delta\downarrow0$. They fit inside the balls for small enough $\delta$. Let $D$ be the union of the inclusions and satellites. Links will be added later.

In these coordinates use the shifted forms at parameter $t$,

$$
 q_E^t(u)=\delta^2\int_D|\nabla u|^2+M\delta^2\int_{D^c}|\nabla u|^2-t\int|u|^2,
$$
$$
 q_M^t(u)=\delta^2\int|\nabla u|^2-t\int_D|u|^2-(t/M)\int_{D^c}|u|^2.
$$

Their mass densities are respectively $1$ and $\mathbf1_D+M^{-1}\mathbf1_{D^c}$. For physical coordinates $y=\ell x$, the common parameter is $t=M\delta^2\ell^2\omega^2$. The final scaling is in Section 8.

**Cell test.** At fixed finite parameters suppose on each cell there are $k$ independent zero-trace tests spanning a space where $q\le -c\|u\|_2^2$, and the $(k+1)$st Neumann eigenvalue of $q$ in unweighted $L^2$ is at least $c>0$, with a common $c$. The index can depend on the polarization and parameter. This excludes the parameter on the whole plane.

Indeed take the interior of a finite union of closed cells and impose exterior Dirichlet conditions via $H_0^1$. The direct sum of cell Dirichlet spaces is contained in this space under zero extension, and restriction maps this space into the direct sum of cell Neumann spaces. Cell boundaries have measure zero. Min-max brackets the shifted eigenvalues away from $(-c,c)$ by counting the total negative dimension. These bounded domains have compact Dirichlet embedding by zero extension. Exhaust by all cells meeting expanding balls. For each $L^2$ right hand side the inverse gives uniform $L^2$ bounds and then $H^1$ bounds by ellipticity, with zero extension. A weak subsequence solves the whole-plane shifted equation first on compact tests, then on $H^1$. Thus the unweighted shifted self-adjoint operator is onto and has bounded inverse. Equivalently the weighted one is invertible, since the mass and its inverse are bounded. All arguments tolerate a sufficiently small change of $t$ by the mass bound. No conclusion here depends on a typical cell or on periodic approximation.

We use the following uniform compactness observation. After a subsequence, centered cells converge in Hausdorff distance by convex compactness and their indicators converge almost everywhere. The gauges of $C$ are uniformly Lipschitz with constant 2 by subadditivity and the inner radius. On the unit circle they are bounded below by $1/2$. Thus the radial maps from the unit disk and their inverses are uniformly bi-Lipschitz, also on radial enlargements. Reflection on an outer annulus followed by a cutoff gives uniform extensions to a common ball. Bounded $H^1$ sequences consequently have weak $H^1$ and strong $L^2$ subsequences there. For uniformly positive bounded stiffnesses at fixed parameters, almost-everywhere convergence of the cell indicators and stiffnesses gives lower semicontinuity of the gradient energy by weak convergence after multiplication by their square roots. One can always rotate into the template frame.

## 3. Removing both types of resonance collisions

For each $j\in F$ we want a simple first Dirichlet eigenvalue $j$ in the main piece with nonzero integral, and no other Dirichlet eigenvalue anywhere in the assembly list equal to $j$. Here and below, “other” excludes the designated copy at $j$. We also want to avoid all $s_i$ in a different free-space problem on each assembly.

**Main piece.** Take a rectangle $(0,a)\times(0,d)$. Choose $a^2/d^2$ irrational and avoid the countably many isolated aspect ratios where a ratio of a Dirichlet eigenvalue to the first lies in $F/F$. Indeed the ratios are
$(r^2/a^2+n^2/d^2)/(1/a^2+1/d^2)$ for positive integers $r,n$. The only persistent coincidences besides 1 are $r=n=k>1$ with $k^2\in F/F$. All eigenvalues are simple at this choice. For the finitely many offending $k$, displace the side $x=a$ outward by $\tau f(y)$ with a nonzero smooth nonnegative bump supported so close to, but away from, $0$ that
$\sin^2(k\pi y/d)>\sin^2(\pi y/d)$ throughout its support for every such $k$.

Here is the derivative justification. Pull the forms back by $I+\tau V$ with $V=(f(y),0)$ at that side and smoothly zero near the others. The pulled-back gradient and mass forms are analytic near zero, with a common Dirichlet domain. For an isolated simple eigenpair the normalized eigenvalue equation has an invertible linearization in eigenfunction and eigenvalue by inversion on the orthogonal complement, giving differentiability. Testing the derivative against the original normalized mode $u$ cancels its variation and gives

$$
 \lambda'=\int ((\mathrm{div}V)(|\nabla u|^2-\lambda u^2)-2\nabla u\cdot DV\nabla u)
 =-\int_{x=a} f|\partial_xu|^2.
$$

The last equality follows by integrating the divergence of $V(|\nabla u|^2-\lambda u^2)-2(V\cdot\nabla u)\nabla u$. For mode $(k,k)$ the relative derivative is a common negative factor times $\int f\sin^2(k\pi y/d)$. Thus the unwanted ratios move off their values. All remaining ratios in a bounded range stay separated for small $\tau$, and uniform comparison of the pulled-back forms excludes intrusions from high indices. Dilate a copy of the resulting piece to put its first eigenvalue at $j$. Its first eigenfunction can be taken positive. The pieces are bounded connected Lipschitz domains with connected exterior.

**Satellite.** For each piece $A$ use $\Omega=A\cup B_r(z)$ with fixed center far enough away for disjoint closures and small $0<r<r_0$ so the disk's Dirichlet spectrum lies above $\max F$. Consider

$$
 X=\{u\in H^1_{\rm loc}(\mathbb R^2):\nabla u\in L^2\},\qquad
 \|u\|_X^2=\int_{\mathbb R^2}|\nabla u|^2+\int_\Omega|u|^2.
$$

This is a Hilbert norm. On every large fixed ball the norm controls $H^1$ by Poincaré with anchor $A$, so completeness follows by taking local limits. Restriction to $\Omega$ is compact. For the quotient $\int|\nabla u|^2/\int_\Omega|u|^2$ the finite generalized eigenvalues start at the simple zero of constants and increase to infinity, counting multiplicities. In fact the compact mass operator in $X$ has nonzero eigenvalues $1/(1+\lambda)$, and infinite rank by interior tests. Its kernel, if present, is automatically positive for the shifted form on nonzero vectors. The vector space is independent of $r$.

Every positive indexed eigenvalue decreases **strictly** as $r$ increases. On the span through the old index the quotient cannot increase. Equality to the old top positive value requires a top eigenfunction for the old problem and vanishing on the new open annulus. Such an eigenfunction satisfies $-\Delta u=\lambda\mathbf1_\Omega u$ on the plane. Harmonic uniqueness forces zero throughout the connected exterior. It then solves the constant-coefficient Helmholtz equation across each boundary in neighborhoods missing the other component, since the exterior values are zero. Analytic uniqueness into each component gives zero everywhere. Compactness of the finite-dimensional unit sphere now yields strictness by min-max, including at multiplicities. This argument only uses uniqueness for a top eigenfunction, never for combinations at different eigenvalues.

Avoid the countably many forbidden radii for which one of these eigenvalues equals a target $s_i$. Do this separately for every template. There are now compact parameter intervals around all $s_i$, with positive distance to every free-space spectrum in the finite list. The disk has changed the second spectral problem while preserving the designated Dirichlet poles exactly.

## 4. TM exclusion on a fixed neighborhood of each target

Fix one compact positive interval $I=[t_-,t_+]$ from Section 3 and one template. Suppose $k_j$ free-space eigenvalues lie below it. The form
$Q_t(v)=\int|\nabla v|^2-t\int_{\Omega_j}|v|^2$
has a negative space of dimension $k_j$ consisting of compactly supported tests, uniformly for $t\in I$. Indeed approximate a basis of the low eigenspace in $X$. First truncate real and imaginary parts at a large height. For bounded functions, a cutoff equal to one on $B_L$, logarithmically linear to zero at $L^2$ and zero beyond has gradient energy $2\pi/\log L$. The product converges in $X$ by this bound and the gradient tail. Thus the negative space fits in $H_0^1(B_R)$ for every sufficiently large $R$.

On the same balls impose $k_j$ linear constraints of mass orthogonality on $\Omega_j$ to the low free-space eigenfunctions. For all sufficiently large $R$ and all $t\in I$,

$$
 \int_{B_R}|\nabla v|^2-t\int_{\Omega_j}|v|^2
 \ \ge\ c_j\left(\int_{B_R}|\nabla v|^2+\int_{\Omega_j}|v|^2\right)
 \tag{1}
$$

on this subspace of $H^1(B_R)$. Otherwise take $R\to\infty$, normalize the parentheses to one and take left side at most $o(1)$ at $t_+$. The inclusion mass stays bounded below by $(1-o(1))/(1+t_+)$. Anchored local compactness and a diagonal limit give a nonzero member of $X$ satisfying the constraints with $Q_{t_+}\le0$, contradicting the compact mass decomposition. In particular a remote nearly constant field has not been discarded by assuming decay at infinity.

Scale each ball of radius $b$ back to radius $b/\delta$. Both terms in the limiting TM form with exterior mass zero scale by $\delta^2$ in dimension two. Take $\delta$ small enough for all intervals and templates. The disjoint negative tests give $\sum_j k_j$ zero-trace tests per cell. Add (1) over the balls and include the remaining nonnegative gradient energy. With $\delta$ now fixed this controls the full $H^1(C)$ norm on the constrained subspace, uniformly in $C$, by Poincaré with anchor one fixed inclusion. This last estimate also follows by the compactness of Section 2, since any offending normalized limit would be constant and zero on the anchor. Restoring the missing term $-t/M$ on the host preserves positivity for all sufficiently large finite $M$ and only strengthens the negative tests. This proves the TM cell test throughout each $I$.

## 5. TE exclusion just above every selected pole

Keep $\delta$ fixed. In the Neumann space, the limiting constraint as $M\to\infty$ forces a constant on the connected host of the cell. In the absence of links the admissible functions have precisely the form

$$
 v=c+u,\qquad u\in H_0^1(D\cap C)
$$

with $u$ extended by zero. This follows from the Sobolev trace theorem on the separated Lipschitz components. Write the scaled Dirichlet eigenvalues of $-\delta^2\Delta$ there as $\lambda_l$, the normalized modes as $\phi_l$, and $m_l=\int\phi_l$ using a real basis. These data are identical in each cell. At $s=s_i$ let $l=*$ designate the unique pole $\lambda_*=s$, with $m_*\ne0$. The limiting form is

$$
 \sum_l(\lambda_l-s)|u_l|^2
 -2s\,\mathrm{Re}\left(\bar c\sum_l m_lu_l\right)-s|C||c|^2.
 \tag{2}
$$

Complete the squares on all $l\ne *$ by replacing $u_l$ by $u_l-sm_l c/(\lambda_l-s)$. The change is bounded with bounded inverse even in the form norm since $\sum m_l^2=|D\cap C|$ and the other poles stay away. One is left on $(u_*,c)$ with a Hermitian block
$\left(\begin{smallmatrix}0&-s m_*\\-s m_*&a_C\end{smallmatrix}\right)$
where $a_C=-s|C|-s^2\sum_{l\ne *} m_l^2/(\lambda_l-s)$. Its determinant is strictly negative for **every** cell area. It contributes one negative and one strictly positive direction. The negative index is thus

$$
 k=\#\{l:\lambda_l\le s\}.
$$

There is a uniform positive lower bound relative to $L^2(C)$ on a codimension-$k$ subspace of the constraint space. Indeed $a_C$ lies in a compact interval, the positive block eigenvalue stays away from zero, and the positive diagonal terms are separated from zero. The coordinate change and $\|c+u\|_2\le |C|^{1/2}|c|+\|u\|_2$ give the bound. This is where uniformity over the cell arrangement enters.

For all sufficiently large finite $M$ the unconstrained Neumann $(k+1)$st eigenvalue at $s$ is still uniformly positive. Otherwise choose $M\to\infty$ and cells with $k+1$ orthonormal vectors on whose span $q_E^s\le o(1)\|v\|_2^2$. In the common frame take the limit of Section 2. The vectors remain orthonormal, have zero gradient off the fixed inclusions inside the limiting cell by the diverging penalty on every interior host compact set, and give a nonpositive $(k+1)$-space in (2) by weak lower semicontinuity on the inclusions. This is impossible.

Choose $\theta>0$ sufficiently small so that **simultaneously** $t_i=(1+\theta)s_i$ lies inside its TM interval, and the TE Neumann lower bound at $s_i$ exceeds $2\theta s_i$. At $t_i$ the first $k$ Dirichlet modes extended by zero are strictly negative with margin at least $\theta s_i$. Thus both cell tests hold. Further restrictions making $\theta$ smaller or $M$ larger are harmless at this stage. The estimates need not be uniform as $\delta$ or $\theta$ tends to zero.

## 6. Spectral points to separate the gaps

Just testing the resolvent at several frequencies could count a single gap several times. For each marker $p$ take the main first Dirichlet mode $e$ of that assembly in one cell, normalized in ordinary $L^2$ and extended by zero. Its integral has absolute value $O(\delta)$. Write $a_E=q_E^0$. We claim that for a constant $C_0$ independent of small $\delta$, and then $M$ sufficiently large depending on $\delta$,

$$
 |q_E^p(e,v)|\le C_0\delta
 \left(a_E(v)+\|v\|_2^2\right)^{1/2}.
 \tag{3}
$$

It suffices to bound tests on the single cell with local energy plus mass at most one. For fixed $\delta$ and $M\to\infty$ a subsequential limit has the form $c+u$ from Section 5. The functional on the left converges by weak convergence on the fixed main inclusion. By the eigenfunction identity tested against $u$, the absolute limit is $p|c||\int e|$. Since the host area is uniformly bounded below, $|c|$ is bounded independently of $\delta$. Taking slack in the constant proves (3) by contradiction, uniformly over the cells. This is a dual form estimate, with no assertion of a square-integrable interface flux.

For the corresponding nonnegative TE operator $T$, the squared dual norm for a normalized $e$ is

$$
 \int_{[0,\infty)}\frac{(\lambda-p)^2}{1+\lambda}\,d\langle E_T(\lambda)e,e\rangle.
$$

This follows from form calculus using $(T+1)^{-1/2}$. Outside any fixed small open interval about $p$ the integrand has a strictly positive infimum. Choose these marker intervals with closures on the appropriate sides of their targets and inside the squared windows, still so after division by $1+\theta$ for all sufficiently small $\theta$. In choosing $\delta$ in Section 4 also require $(2C_0\delta)^2$ smaller than all these infima. We may thus lose a factor two in (3). There must be TE spectrum in every marker interval.

## 7. Connecting the high phase at positive thickness

Join every pair of sites at distance at most 5 by closed segment tubes of radius $h$. This graph is connected by sampling a segment between sites at mesh at most 1 and choosing sites within 2 of the mesh points. In each assembly join the cell site by segments to fixed interior points of the main piece and satellite, also thickened by $h$. Include all these tubes in $D$. At each site optionally add a high disk of radius $Lh$, for a fixed large $L$. Use interiors with contacts filled, or equivalent representatives modulo null sets.

Packing bounds the number of segments meeting any fixed-radius ball enlarged by one, uniformly for $h<1$. The added area in each cell is $O(h)+O(L^2h^2)$ uniformly. At **fixed** $\delta,M,\theta,L$ the tests in Sections 4–6 persist for all sufficiently small positive $h$. In fact the extra high phase decreases the TE stiffness and increases the TM mass, so all negative tests persist. For a possible failure of the positive bounds take $h\downarrow0$ and Neumann low spaces of excessive dimension. Normalize in $L^2$, rotate the cells back and pass to a common subsequence as in Section 5. Uniform ellipticity holds now even in the added tubes. Their indicators tend to zero in measure and almost everywhere along a subsequence. Lower semicontinuity as in Section 2 and convergence of mass would violate the pre-link positive bound in the limiting cell. The pre-link estimates were proved for all convex cells with the indicated radii. Similarly a local unit-energy test violating (3) with doubled constant has a weak limit of energy plus mass at most one. The functional on $e$ is unchanged on its support and converges to the old one, a contradiction. This argument avoids taking a simultaneous thin-link and infinite-contrast limit.

The high phase is now connected. For small enough $h$, every cell has positive low area uniformly and also positive high area. Distances to either phase are bounded by the cell diameters.

## 8. Order of choices and law

First fix the windows, markers, templates, TM intervals and a small upper limit for $\theta$ from the marker positions. Take $\delta$ small using Sections 4 and 6. Choose $M$ large and finite using Sections 4–6, then reduce $\theta$ to meet Section 5. Fix $L$ as below and finally choose $h>0$ small by Section 7. Rescale the entire field by

$$
 \ell=\frac{\sqrt{1+\theta}}{\delta\sqrt M}.
$$

Now the physical frequency $w_i$ is strictly in the common resolvent with an open interval about it, while each of its two marker intervals contains physical TE spectrum after the change of variables. This traps distinct joint gaps inside the prescribed windows, deterministically for all allowed placements and marks.

For the law use saturated random parking in the plane from a homogeneous Poisson rain with exclusion distance 1. Separation and saturation give the required bounds. Assign independent Haar orthogonal frames and independent fair optional-disk bits to the accepted sites using independent marks of the proposals. All rules are equivariant. We use [Gloria and Penrose, Proposition 2.1 and Lemma 2.4](https://arxiv.org/abs/1203.1140) for the parking law and exponential stabilization, including spatial scaling. The probability of changing the configuration in a fixed unit box by truncating the rain outside distance $r$ is at most $C e^{-cr}$. This holds with marks coupled on common proposals. The material in a fixed box depends only on a fixed enlargement of the accepted marked pattern, by the length, cell and template bounds. Truncations for two distant boxes are independent at one third their separation. Thus covariances of bounded local observables decay exponentially at fixed box size, yielding mixing by approximation, hence translation ergodicity. The centered covariance of the indicator is integrable with continuous, absolutely continuous spectral density by Fourier inversion in distributions. The same autocorrelation is obtained almost surely under spatial averaging by ergodicity, first against a countable dense set of compactly supported tests and then by boundedness.

For strict positivity at zero, in $B_{Lh}$ about each site there are no original inclusions for small $h$ because their offsets from all sites are bounded away from zero. At most a fixed number $N$ of tubes meet this ball when $Lh<1$. Each covers at most $4Lh^2+\pi h^2$ there by the strip and end caps. Choose $L$ with $\pi L^2>N(4L+\pi)$. The optional disks are disjoint, and each bit then changes the integrated indicator by at least $c_L h^2$ in a window containing that disk, regardless of other bits. Conditional on sites and frames the variance of the integrated indicator on a large ball is at least a positive constant times its area by independence and the covering bound. Dividing by area and using integrability of the covariance gives a strictly positive covariance integral. Multiplication by $M-1$ and spatial rescaling preserve positivity of the centered density at zero.

Finally, a nonzero period would support the spatially averaged diffraction on the set of wave vectors with period phase one, a null set. The almost sure nonzero absolutely continuous part excludes even a realization-dependent period. This proves the claim.
