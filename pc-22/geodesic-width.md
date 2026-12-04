# The unrestricted hoop width of the cubic constant-width shells

For the smooth surfaces of revolution with support $h(c)=1+a c^3$, the least upper bound of the normalized Birkhoff hoop width over $1/8\le a\le1/4$ is attained at $a=1/8$ and is strictly between **0.99828587917 and 0.99828587923**. The shell energy is $1/2$ in these units. The earlier optimal parallel-plane sweep in the same family gave an interval centered at 0.998701425. A family of tilted closed geodesics supplies the new result. The official certificate accompanying the issue concerns plane sweeps. The unrestricted result has a separate real-ball and rational certificate.

## Which geodesics determine the width?

Let $\ell$ be the length of a shortest nonconstant closed geodesic. Each surface here is smooth and strictly positively curved. By Calabi–Cao the shortest geodesic is simple. The Birkhoff minimax gives $\ell\le\beta$ even if only level sets of two-critical-point Morse functions are allowed. Conversely, take a shortest geodesic. A thin Fermi collar has shorter, strictly inward-bending parallel curves on both sides: the tangential Jacobi field has scalar length factor $J(t)$ with $J(0)=1$, $J'(0)=0$, $J''=-KJ<0$. Evolve an outer collar leaf inside each cap by geodesic curvature flow. Positive inward curvature persists by the maximum principle, so its leaves are strictly nested. Grayson's theorem gives extinction at a point or subsequential convergence to a closed geodesic. The second alternative is impossible because the initial length is already below $\ell$. The central collar and the two nested contractions thus sweep the sphere with maximum length $\ell$. In the smooth-function definition one may round the flow joins in short collars (positive normal speed and strict length slack there) and replace each arbitrarily small, near-round terminal cap by star-shaped leaves ending in concentric coordinate circles. These adjustments yield two-critical-point sweeps bounded by $\ell+\epsilon$ for any $\epsilon>0$. Hence $\beta=\ell$. [Calabi and Cao, Theorem D](https://doi.org/10.4310/jdg/1214453180) · [Grayson, Shortening embedded curves](https://annals.math.princeton.edu/1989/129-1/p03) · [Gibbons, Birkhoff's invariant](https://arxiv.org/abs/0903.1580)

Write $c=\cos\theta$ for the vertical component of the outward normal. The cylindrical radius, principal meridional radius and signed round-latitude coordinate are

$$\rho=(1-2ac^3)\sqrt{1-c^2},\quad R=1+6ac-8ac^3,\quad
x=\operatorname{sign}(c)\sqrt{1-\rho^2}=c\sqrt{Q},\quad Q=1+4ac(1-c^2)(1-ac^3).$$

Here $x_c=R(1-2ac^3)/\sqrt Q>0$ and $A(x)=x/c=\sqrt Q$ extends smoothly at the equator. With $\rho=\sin\vartheta$, $x=\cos\vartheta$, the metric becomes $A(x)^2d\vartheta^2+\sin^2\vartheta\,d\varphi^2$. In particular the meridian and equator both have length $2\pi$. For the meridian integrate $2\int_0^\pi R\,d\theta$.

For Clairaut parameter $0<b<1$ let $s=1-b^2$, $y=\sqrt{s}\sin t$, $A_e(y)=[A(y)+A(-y)]/2$, and let angle brackets denote $(2/\pi)\int_0^{\pi/2}(\cdot)\,dt$. Over one full oscillation in latitude the azimuth and arclength are

$$\Delta/(2\pi)=\left\langle b A_e(y)/(1-y^2)\right\rangle,\qquad L/(2\pi)=\langle A_e(y)\rangle.$$

These formulas follow by integrating the unit-speed equations with $\rho^2\dot\varphi=b$. The round factor $\langle b/(1-y^2)\rangle$ equals one. Also $Q>1/4$ throughout: $|c|(1-c^2)\le 2/(3\sqrt3)$ and $4a(1+a)\le5/4$. Thus $\Delta>\pi$. A simple closed tilted geodesic winds once on the annulus away from the poles: its azimuth increases and an embedded essential loop has primitive winding. If it completes $k$ oscillations, $k\Delta=2\pi$, so $k=1$.

## The normalized one-dimensional action

Set $U(a,c)=4ac(1-ac^3)/[(1+\sqrt Q)(1-2ac^3)^2]$. Then $U(a,c(x))=(A(x)-1)/(1-x^2)$, including at the poles by continuity. Define its even part in $x$ as $U_e(a,x)$. The normalized radial action plus the Clairaut parameter is

$$F(a,s)=1+s\langle \cos^2 t\, U_e(a,\sqrt{s}\sin t)\rangle.$$

Indeed the radial part is $(1/\pi)\int_{\vartheta_-}^{\vartheta_+} A(\cos\vartheta)\sqrt{1-b^2/\sin^2\vartheta}\,d\vartheta$. For the round sphere this integral is $1-b$. Differentiating it in $b$ gives $-\Delta/(2\pi)$, since its endpoint integrands vanish. Adding $b$ gives the displayed $F$, with derivative in $b$ equal to $1-\Delta/(2\pi)$. At a critical point the geodesic closes and $F=L/(2\pi)$ by the action identity $F=b+[L-b\Delta]/(2\pi)$. Both endpoint values are one. The classification above proves
$$\beta/(2\pi)=\min_{0\le s\le1}F(a,s).$$
This uses the standard return-action principle for surfaces of revolution. The explicit cubic kernel, amplitude comparison, and certified minimization below specialize it to these shells. [Abbondandolo, Bramham, Hryniewicz and Salomão, Sections 2–3](https://arxiv.org/abs/1808.06995)

## Certified global extremum

1. At $a=1/8$ the program verifies $|U(a,c)-P(c\sqrt Q)|<2\cdot10^{-11}$ for *every* $c\in[-1,1]$. It uses an eighth-order Taylor remainder with 192-bit Arb arithmetic on 562 rational cells. The file contains the integer coefficients of $P$, so constructing the fit is optional. The weighted action error is at most $10^{-11}$.
2. If $p_i$ denotes the power coefficients of $P$, its integral is the rational polynomial
   $$F_P(s)=1+\sum_{j\ge0}p_{2j}\frac{\binom{2j}{j}}{4^j(2j+2)}s^{j+1}.$$
   Exact Bernstein subdivision proves the stated lower bound everywhere and excludes every minimizer outside $[.66,.67]$. Evaluation at the single rational $s=.66411$ proves the upper bound.
3. At fixed $x$ implicit differentiation gives $c_a=-2c^2(1-c^2)/R$. In particular $c(a,x)$ decreases with amplitude. The surprisingly short formula
   $$\partial_a U(a,c(x))=\frac{2x}{R(1-2ac^3)^2}$$
   holds at fixed $x$. For every $s\in[.66,.67]$ and every $a$ in the target interval, interval integration gives $\partial_a F<-0.01542$. The certificate covers 16 amplitude boxes by 64 angular cells apiece. Evaluations of $c$ at the rectangle corners enclose the whole inverse by monotonicity in both arguments. Floating Newton is used only to propose a trial point: $x_c\ge1/6$ yields a rigorous a posteriori root error at most six times the absolute residual. This derivative bound follows from $R,1-2ac^3\ge1/2$ and $\sqrt Q<3/2$. Fix any minimizing $s$ at $a=1/8$. Its action strictly decreases with increasing $a$, proving that the maximum of the unrestricted width is attained at the left endpoint only.

A separate integration of the unit-speed geodesic equations (shooting for one azimuthal turn) gives normalized length 0.9982858791981168 at $1/8$. At $1/4$ the same diagnostic gives a closed orbit of normalized length 0.9933733988077. The rigorously bounded quantity is the uniform value above. [Interval and rational certificate](certify_geodesic.py) · [Polynomial data](geodesic-polynomial.json) · [Independent shooting diagnostic](independent_geodesic.py)

## Small-amplitude law

Analyticity of the inverse on the compact real domain for small $|a|$ permits a uniform even expansion. The first nonconstant coefficient is $F_2(s)=-3s^2(1-s)/4$. It has a unique nondegenerate global minimum at $s=2/3$. The scaled function $(F-1)/a^2$ extends smoothly there and uniformly on the interval, so for sufficiently small nonzero $a$ the global minimizer follows the analytic branch near $2/3$. Expanding $c_a$ and $\partial_a U$ and integrating monomials gives

$$s_*(a)=\frac23-\frac{14}{81}a^2+O(a^4), \qquad
\frac{\beta}{2\pi}=1-\frac{a^2}{9}+\frac{91a^4}{972}-\frac{1577a^6}{6561}+O(a^8).$$

For example $F_4(s)=21s^3(s-1)(91s^2-125s+40)/64$. The order-six minimum includes the displacement of the optimizing geodesic. The previous parallel-plane sweep has leading coefficient $-1/12$. The present computation therefore separates plane sweeps from the intrinsic width already at second order. The conclusion concerns this explicit family of shell cuts. [Exact symbolic expansion](expand_geodesic.py)
