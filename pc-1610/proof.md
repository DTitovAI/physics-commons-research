# A strictly smaller Lieb–Oxford constant for spherically nonincreasing two-electron densities

Denis Titov · 4 December 2026

Let $\rho\ge 0$ on $\mathbb R^3$, $\int\rho=2$, and $\rho\in L^{4/3}$. Write $H=\tfrac12\iint \rho(x)\rho(y)/|x-y|$, $J=\int\rho^{4/3}$, and $W$ for the minimum pair Coulomb energy over all joint laws with marginals $\rho/2$. Let $\Lambda_2=\sup_\rho (H-W)/J$ and let $\Lambda_2^\downarrow$ be the same supremum over densities spherically symmetric and nonincreasing about some center.

**Theorem.** $\Lambda_2^\downarrow<\Lambda_2$. In particular a sequence of spherically nonincreasing densities, allowing arbitrary centers and length scales, cannot approach the unrestricted sharp constant. The proof gives no numerical size for this strict gap. Spherical densities with an interior region of increasing density are allowed in the unrestricted problem.

## Radial transports

Take the center as the origin and put $M(r)=4\pi\int_0^r t^2\rho(t)\,dt$. Let $q$ be its generalized inverse on $(0,2)$ and $f(r)=q(2-M(r))$, defined $dM$-almost everywhere. The shell theorem and two-particle radial transport give

$$
H=\int_0^\infty \frac{M(r)}r\,dM(r),\qquad
W=\frac12\int_0^2 \frac{dt}{q(t)+q(2-t)}.
$$

For the second equality, antipodal directions maximize separation at fixed radii. Among joint laws of the radii, opposite quantiles minimize the mean of $1/(r+s)$. Indeed $1/(r+s)=\int_0^\infty e^{-zr}e^{-zs}\,dz$. At every $z>0$, the opposite-quantile coupling simultaneously attains the Fréchet lower bound for joint lower-level events in the radii, and hence minimizes the mean product of the two decreasing exponentials by layer integration. An independent uniform direction followed by its opposite realizes both radial marginals and the optimal angle. These radial formulas and their connection to the first variation are established in the strictly correlated electron literature. [Seidl, Vučković and Gori-Giorgi, Appendix A](https://arxiv.org/abs/1508.01715)

For a smooth test function $h$ compactly supported in $(0,\infty)$, transport radius $r$ to $r+\epsilon h(r)$. Both signs of sufficiently small $\epsilon$ give increasing diffeomorphisms, preserve mass and carry quantiles to the transported quantiles. With a dot denoting the derivative at zero, the three exact first variations are

$$
\dot H=-\int \frac{M(r)}{r^2}h(r)\,dM(r),\qquad
\dot W=-\int \frac{h(r)}{(r+f(r))^2}\,dM(r),\qquad
\dot J=-\frac13\int 4\pi r^2\rho(r)^{4/3}
          \left(h'(r)+\frac{2h(r)}r\right)dr.
$$

The two quantile terms in $\dot W$ have equal integrals by $t\mapsto2-t$. The last identity follows from the radial Jacobian $(1+\epsilon h/r)^2(1+\epsilon h')$. Compact support of $h$ away from zero justifies differentiation also for a merely integrable density of finite $J$.

At a stationary density for unrestricted radial variations, set $C=(H-W)/J>0$. Using $\dot H-\dot W-C\dot J=0$ and testing with $r^2h(r)$ gives the local distributional equation

$$
(\rho^{4/3})'=\frac3C\,\rho(r)\left\{\frac1{(r+f(r))^2}-\frac{M(r)}{r^2}\right\}.
\tag{1}
$$

The right side is locally integrable away from zero, with its value taken as zero on vacuum. Thus $\rho^{4/3}$ has a locally absolutely continuous representative there. On compact subintervals of the positive set, $y=\rho^{1/3}$ is locally absolutely continuous and

$$
y'(r)=\frac3{4C}\left\{\frac1{(r+f(r))^2}-\frac{M(r)}{r^2}\right\}
\quad\text{almost everywhere.} \tag{2}
$$

## The central obstruction

Suppose a compactly supported spherically nonincreasing density were stationary for all the radial variations above. Its positive set extends from the origin to an essential outer radius $0<R<\infty$. The radial cumulative mass is then strictly increasing on $(0,R)$. In particular, $f(r)\to R$ as $r\downarrow0$ and $f$ stays bounded below by a positive constant near zero.

The finite $L^{4/3}$ norm and Hölder give $M(r)=O(r^{3/4})$. Consequently (2) first gives $|y'|=O(1+r^{-5/4})$. Integrating from a fixed interior radius yields $y=O(r^{-1/4})$, hence $\rho=O(r^{-3/4})$ and $M(r)=O(r^{9/4})$. Now $M(r)/r^2\to0$. Substitution back into (2) gives a finite limit for $y$ at zero and the strictly positive one-sided slope

$$
y'(0+)=\frac{3}{4CR^2}.
$$

In fact the right side of (2) tends to that constant, so $y$ strictly increases on a sufficiently small interval. This contradicts the assumed monotonicity. The argument includes densities initially allowed to diverge at the center. For a stationary compact radial profile positive throughout $(0,R)$, the same argument applies at the center without a monotonicity assumption, and the outer interior slope tends to $-3/(4CR^2)$ because $M(r)\to2$ and $f(r)\to0$.

## Passing from nonattainment to a strict gap of suprema

We use the fixed-particle compactness argument of Rosenzweig. Proposition 5.1, specifically its proof through (5.12)–(5.13), applies to an arbitrary maximizing sequence normalized by $J=1$. When $\Lambda_2>\Lambda_1$, the proof extracts, after translation and a subsequence, a weak density profile of full mass two and $J=1$ attaining $\Lambda_2$. The strict lower-particle inequality follows from Theorem 1.1 of the same paper. Every optimizer is compactly supported by Di Marino and Lelotte. [Rosenzweig, Proposition 5.1 and Theorem 1.1](https://arxiv.org/html/2608.17155v1) · [Di Marino and Lelotte, Theorem 1](https://arxiv.org/html/2607.11440v1)

If the two suprema coincided, choose a maximizing sequence of spherically nonincreasing densities centered at zero. A mass-preserving dilation fixes $J=1$ and preserves the class. Every member satisfies $\rho_n(r)\le 3/(2\pi r^3)$ by integrating over the ball of radius $r$. A translate at distances tending to infinity therefore has vanishing mass on every fixed ball and cannot have a nonzero weak profile. The translations extracting the full-mass profile stay bounded. Passing to a subsequence makes their centers converge. The weak limit remains spherically nonincreasing about the limiting center: after undoing the bounded translations this follows from weak closedness of the convex cone of centered radial nonincreasing functions in $L^{4/3}$. For strong closedness one can pass to an almost-everywhere convergent subsequence of their one-dimensional radial representatives. Translation continuity on dual test functions identifies the translated weak limits.

This produces a compact spherically nonincreasing optimizer. As an unrestricted optimizer it is stationary for every radial variation above and has $C=\Lambda_2>0$. The central obstruction excludes it. This proves the theorem. $\square$

## Certified lower bound for the unrestricted problem

Separately, the integer shell witness in this repository gives

$$
\Lambda_2/A_3\ \ge\ 1.70136270526712,\qquad
A_3=\tfrac34(3/\pi)^{1/3}.
$$

The official upper endpoint $1.7013627166587932$ encloses the same trial ratio. Equation (2) guided the search, with outer radius one, by solving for a trial profile and concentrating shell boundaries according to $(r\,|y y'|)^{2/3}$ with a small positive floor. The numerical iteration only constructs the witness. The official checker evaluates its integer shell radii and masses with outward enclosures. The previous community witness had certified lower endpoint $1.7013605406392474$. [Previous issue 196](https://github.com/OpenRSI-Foundation/physics-commons/issues/196) · [Official output](check_output.txt) · [Shell witness](submission/shells.json)
