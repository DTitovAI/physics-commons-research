# An explicit lower bound and effective enclosures for the random plane wave

Denis Titov · Independent researcher · PC-11717

Let $f$ be the real stationary Gaussian field of covariance $J_0(|x-y|)$ in the plane. For its number $N(R)$ of nodal domains contained in the open radius-$R$ disk use exactly the normalization in the question,

$$
\nu=4\pi\lim_{R\to\infty}\frac{\mathbb E N(R)}{\pi R^2}.
$$

**Theorem 1.** In this normalization $\nu>11/1000$.

**Theorem 2.** For every integer $R\ge1$, let $m=4R+1$ and $\eta=R^{4R}/(4R)!$. The explicitly specified random polynomial in Section 5 uses $2m+1$ independent standard real Gaussians. If $C_m(R)$ counts its compact zero curves inside the disk, then

$$
\left|\nu-\frac{4}{R^2}\mathbb E C_m(R)-\frac{\sqrt 2}{R}\right|
\le \frac{\sqrt 2}{R}+96\pi\eta .
\tag{1}
$$

This supplies an effective characterization to arbitrary absolute error by finite integrals. The lower bound is evaluated separately and does not require computing those high-dimensional integrals. Neither an elementary value nor a separation from the percolation prediction is claimed.

## 1. From good circles to domains

We use the empty-circle observation of [Ingremeau and Rivera, Lemma 2.2](https://arxiv.org/pdf/1803.02228). Write $r=71/20$, $j=j_{0,1}$, the first positive zero of $J_0$. We verify $J_0(r)<0$ and $j>2.4048$ below. Call a center good when $f$ does not vanish on the circle of radius $r$ about it, and write $p$ for the probability. Almost surely the field is smooth, solves $\Delta f+f=0$, and has regular zero set. These facts follow from the compact circular spectral representation and the nonsingular joint law of $(f,\nabla f)$, or from the argument in Section 6. Its circle average equals $J_0(r)f(x)$ by the plane-wave expansion, simultaneously at all centers by continuity. A good center has the opposite sign to its entire circle. Its domain $D$ therefore lies inside that disk.

Let $G_D$ consist of **all** good centers in one such domain. Then $D-G_D\subset B_r$. The first Dirichlet eigenvalue of $D$ is 1, since the field is a one-sign eigenfunction with zero boundary. The regular nodal curves in a compact set have finitely many local charts, so the bounded domains here have smooth boundary. By Faber–Krahn and planar Brunn–Minkowski,

$$
|D|\ge\pi j^2,\qquad
\sqrt{|G_D|}+\sqrt{|D|}\le\sqrt{\pi}\,r .
$$

In particular $|G_D|\le\pi(r-j)^2$. This bounds the area of the set of centers using the area needed by the domain itself. Good centers in $B_{R-r}$ belong to domains counted by $N(R)$. Integration and stationarity give $\pi(R-r)^2p\le\pi(r-j)^2\mathbb E N(R)$, hence

$$
\nu\ge \frac{4p}{(r-j)^2}\ge\frac{4p}{(r-2.4048)^2}.
\tag{2}
$$

## 2. Marking the circle by angular energy

By the Fourier expansion of the circular spectral integral, the field on the test circle has the law

$$
J_0(r)Z+\sum_{n\ge1}\sqrt2 J_n(r)(A_n\cos n\phi+B_n\sin n\phi),
$$

where $Z=f(0)$ and all displayed Gaussian coordinates are independent standard normals. Signs of Fourier modes may be absorbed into the normals. The tails converge smoothly. By symmetry condition on $Z=h\ge0$, and denote the random sum by $Y$. Its angular mean vanishes. The event of no zeros for $h>0$ is exactly $\max Y<|J_0(r)|h$. Its probability increases with $h$. The variance of $Y$ is $1-a$ with $a=J_0(r)^2$ and the variance of $Y'$ is $r^2/2$, by the directional derivative variance $1/2$.

Use the five positive integers $(p_1,\ldots,p_5)=(2,96,90,35,4)$ and attach nonnegative weights
$$
S=\frac12\sum_{n=1}^5 p_n(A_n^2+B_n^2),\qquad
b_k=e^{-S}S^k/k!,\quad k\ge0 .
$$
They sum to 1. Write $M_h$ for the number of zeros on the circle given $Z=h$. Almost surely all are simple, by the bounded density and smoothness of the process, so $M_h$ is even. Consequently $1_{\{M_h=0\}}\ge 1-M_h/2$. Applying this **separately** under each weight and using nonnegativity gives

$$
\Pr(M_h=0)\ge
B(h):=\sum_{k=0}^{256}\big[\mathbb E b_k-\mathbb E(b_k M_h/2)\big]_+ .
\tag{3}
$$

Truncating drops nonnegative lower bounds. Taking the positive part prior to adding avoids charging all angular profiles for crossings that concentrate on a subset.

## 3. Two power series give every term

For $0\le z<1$ put
$$
v_n=(1+p_n(1-z))^{-1},\quad T=\prod_{n=1}^5 v_n,\quad X_n=2J_n(r)^2,
$$
$$
V=1-a+\sum_{n=1}^5 X_n(v_n-1),\qquad
W=r^2/2+\sum_{n=1}^5 n^2 X_n(v_n-1).
$$
The weight $\sum b_k z^k=\exp(-(1-z)S)$ integrates to $T$. After division by $T$, each of the five selected Gaussian pairs has component variance $v_n$. Independence and angular stationarity persist. The residual and its angular derivative are independent of each other at each point, with variances $V,W>0$. The single-point zero density times conditional mean absolute velocity, integrated over the $2\pi$ circle and **divided by two**, yields
$$
\sum_k z^k\mathbb E b_k=T,\qquad
\sum_k z^k\mathbb E(b_kM_h/2)
= F_h:=T\sqrt{W/V}\exp\!\left(-\frac{a h^2}{2V}\right).
\tag{4}
$$
Indeed the density factor is $\exp(-ah^2/(2V))/\sqrt{2\pi V}$ and the derivative factor is $\sqrt{2W/\pi}$. This is the usual one-dimensional Kac–Rice formula under a Gaussian law. The original expected crossing count is finite, so both generating series converge absolutely for $|z|<1$. Equality for real $z$ near zero determines the coefficients. No approximation to the high-frequency tail of the field was made. The two unmodified variances incorporate all its modes.

## 4. Rational certificate

For $H=96$ the folded normal density on $[i/H,(i+1)/H]$ is at least $\sqrt{7/11}\exp(-((i+1)/H)^2/2)$ since $\pi<22/7$. Use the actual monotonicity of the conditional **event**, irrespective of the behavior of $B$. Thus
$$
p\ge \frac{\sqrt{7/11}}{H}\sum_{i=H}^{5H-1} e^{-(i+1)^2/(2H^2)}B(i/H).
\tag{5}
$$
Both omitted height ranges have nonnegative contributions.

[The verifier](check.py) evaluates (2)–(5) using integers and rational numbers. Its output is in [checks.txt](checks.txt). The right hand side of (5) exceeds $0.00367628$, giving $\nu>0.01121$ and in particular Theorem 1. Here are details to audit the enclosure.

* The Bessel series has terms $(-1)^l(x/2)^{2l+n}/(l!(l+n)!)$. The sums ending at indices 80 and 81 enclose it by the decreasing alternating tail. $J_0(2.4048)>0$ implies the required first-zero bound since $J_0'=-J_1$ and $J_1(x)\ge (x/2)(1-x^2/8)>0$ up to that point.
* For $v_n$, coefficient $k$ is $(1+p_n)^{-1}(p_n/(1+p_n))^k$. The series $zT'/T$ has coefficient $\sum_n(p_n/(1+p_n))^k$ for $k\ge1$. Use formal reciprocals about the positive constant terms. With $L(U)=zU'/U$, the second logarithmic derivative series is $L(F_h)=L(T)+(L(W)-L(V))/2-(ah^2/2)z(1/V)'$. For either output series $U$, $kU_k=\sum_{i=1}^k L(U)_i U_{k-i}$. Only earlier coefficients enter. The nonnegative intersection in this recurrence is justified by (4).
* Endpoints are integers in units of $10^{-130}$ rounded outward. Products use extrema, reciprocals have positive denominators, square roots use integer square roots. For $0\le x\le128$ repeated squaring uses $(1-x/2^{110})^{2^{110}}\le e^{-x}\le(1+x/2^{110})^{-2^{110}}$. All range and precision checks are executable. The lower endpoint for $T_k$ and upper one for $(F_h)_k$ enter (3). No floating point value enters the certificate.

## 5. A finite polynomial model

Let $u=(\cos\phi,\sin\phi)$ have uniform angular measure and let $G_1,G_2$ be independent real isonormal processes on the corresponding real $L^2$ space. Thus $G_i(h)$ is Gaussian and the covariance of two such integrals is the $L^2$ inner product. Set
$$
f(x)=G_1(\cos(u\cdot x))+G_2(\sin(u\cdot x)).
$$
This gives the stated covariance. Define $P_m$ by replacing the two integrands by the real and imaginary parts of $\sum_{k=0}^m(iu\cdot x)^k/k!$. The first uses the constant and even frequencies, the second odd frequencies. In the orthonormal basis $1,\sqrt2\cos(n\phi),\sqrt2\sin(n\phi)$ these use $2m+1$ independent standard normals altogether. All polynomial coefficients are algebraic linear combinations of these normals, by integrating trigonometric monomials. This makes $\mathbb E C_m(R)$ an explicit finite integral.

For $|x|\le R$, any directional derivative of order $l\le2$ in unit directions of $P_m-f$ has standard deviation at most
$$
R^{m+1-l}/(m+1-l)!\le\eta.
$$
Indeed the complex Taylor remainder bound along the real axis is obtained by integrating derivatives of modulus one. Differentiation introduces factors $u\cdot v$ of modulus at most one, and the squared real and imaginary errors add. The same derivatives of $f$ have standard deviations at most one. One may work with smooth versions throughout. On each compact disk the expected sum of absolute Taylor monomial bounds for the field and each fixed order of its derivatives is finite, by the exponential series. Finally $\eta\le 1/24$ at $R=1$, and for $R\ge2$ the factorial estimate gives $\eta\le(e/4)^{4R}<1/10$.

## 6. Quantifying topology changes

Interpolate $g(x,t)=f(x)+t(P_m(x)-f(x))$, $0\le t\le1$. The maps detecting critical zeros are
$$
Z=(g,g_{x_1},g_{x_2})\quad\text{in the interior},\qquad
Z_b=(g,g_s)\quad\text{on the boundary},
$$
where $s$ denotes boundary arclength. The target and space-time parameter dimensions are equal in each case. The covariance matrices have smallest eigenvalue greater than $1/4$. In fact a unit linear combination of the entries at $t=0$ has standard deviation at least $1/\sqrt 2$, and the change has standard deviation at most $\sqrt3\eta$. Thus each joint density is bounded by 1.

Here are details ensuring that the critical points can be counted in this possibly correlated interpolation. On the whole compact cylinder the value maps to the three entries have full rank in the Gaussian coordinates. Near each point choose three deterministic orthogonal Gaussian directions spanning the values. A finite cover and an orthonormal basis of their combined span give finitely many independent normal parameters which still span the values at every point. Freeze the independent remainder. The combined parameter and space-time map is a submersion. Applying Sard's theorem to the projection of its zero set onto the Gaussian parameters gives transversality for almost every choice. Apply this also to the two-entry boundary map, and to the restrictions to all lower dimensional faces. In particular there is no full critical zero on the spatial boundary, and no event at either endpoint time. All event sets are finite by compactness and transversality.

At a zero, the absolute space-time determinants are $|\partial_t g|\,|\det\nabla_x^2 g|$ and $|\partial_t g|\,|g_{ss}|$. Conditional on the respective zero, the remaining Gaussian jets are centered with variances no larger than before conditioning. The time derivative has standard deviation at most $\eta$, the second partials at most 2. Each term in the interior determinant has expected absolute value at most $4\sqrt3\,\eta$ by Cauchy–Schwarz and the fourth Gaussian moment. The two terms together cost at most $16\eta$. On the boundary the curvature $1/R$ contributes a first derivative to $g_{ss}$, so its standard deviation is at most $2+2/R\le4$. The boundary cost is at most $4\eta$.

Multiplying by the density and integrating bounds the expected event counts. For the upper bound alone, integrate the absolute Jacobian times the normalized indicator of a shrinking target ball. The inverse function theorem at the finitely many transverse zeros gives the count in the limit. Fatou's lemma bounds its expectation from above. In the integrals the conditional Gaussian moments times density are continuous and uniformly bounded near target zero by the covariance bound and compactness, so one can take the limit inside the deterministic integrals.

A transverse interior event has nonzero time derivative and nonsingular spatial Hessian. It creates or removes one oval or reconnects two strands. A boundary event has nonzero normal derivative, nonzero time derivative and nonzero second tangential derivative. It creates or removes an arc against the boundary or cuts or joins strands there. Each move changes the number of closed components in the disk by at most one. For a saddle one can check this by pairing the four exits of a small neighborhood via the unchanged outside arcs, allowing exits leading to the boundary. If several events have the same time, make their substitutions in disjoint neighborhoods one at a time. Away from these neighborhoods the regular level curves are carried by a smooth flow, tangent to the disk boundary there, obtained locally by solving $\partial_t g+\nabla g\cdot v=0$ and patching the velocities. This proves
$$
\mathbb E\,|C_m(R)-N(R)|\le16\pi R^2\eta+8\pi R\eta\le24\pi R^2\eta .
\tag{6}
$$
Here each bounded nodal domain has a unique outer simple closed curve. Conversely each compact zero curve bounds the domain adjacent on its inside, even when further curves are nested. A disk contains such a domain exactly when it contains its outer curve, apart from tangencies which almost surely do not occur at a fixed radius.

## 7. Window bias and effective evaluation

With $c=\nu/(4\pi)$, stationarity gives
$$
\mathbb E N(R)\le c\pi R^2\le\mathbb E N(R)+R/\sqrt2.
$$
For the first inequality, integrate the contained-loop count for radius-$R$ disks centered in $B_T$. Each contributing loop lies in $B_{T+R}$ and receives at most $\pi R^2$ of area. For the reverse bound, each loop contained in $B_{T-R}$ contributes at least $\pi R^2$ to the integral of counts of loops meeting the test disk, by fixing a point on the loop. Every meeting loop that is not contained uses at least two boundary crossings for almost every center. The expected number of boundary crossings is $2\pi R/(\pi\sqrt2)$ by the one-dimensional Gaussian zero intensity. Divide by $\pi T^2$ and take $T\to\infty$ in each inequality. This proves (1) with (6).

For completeness the finite integrals have an algorithm with a stopping test. Truncate the standard Gaussian parameter vector to a rational cube. On regular parameters the number of compact curves is bounded by $m^2$, since every oval has a vertical tangency and the square-free part of the polynomial and its generic directional derivative have no common factor. Apply Bézout with degrees at most $m,m-1$. The direction can be chosen away from the finitely many directions annihilating an irreducible factor. Use the same bound times a Gaussian tail bound outside the cube. Subdivide the cube into rational boxes. By real quantifier elimination flag boxes admitting a critical zero in the closed disk or a boundary zero with vanishing tangential derivative. These tests have polynomial coefficients over the real algebraic numbers. The flagged set of parameters before boxing is closed and null by Section 6. Thus the total volume of flagged boxes tends to zero. On each unflagged box the count is constant by regular continuation and computable at the center by semialgebraic triangulation of the zero set in the closed disk with its boundary marked. Count components disjoint from the boundary. Integrate the product normal density by interval bounds, assigning $[0,m^2]$ on unresolved boxes. The bounds converge so the test terminates for every tolerance. Taking $R$ large first makes (1) arbitrarily narrow. This is a computability statement. The direct integrals can be very expensive.
