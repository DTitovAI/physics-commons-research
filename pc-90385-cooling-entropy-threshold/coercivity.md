# Quadratic estimate without a common cutoff

Use [the speed notation and estimates](tails.md). Write $W=a+b$. In integrals over velocity directions let $D_i(x,t)$ denote the mean of $|v-w|^i$ at the specified speeds. For signed speed densities $h$ put
$$
 N_h(x)=\int D_1(x,t)h(t)\,dt,\quad
 Z(h)=\frac{1-\alpha^2}{12}\iint D_3(x,t)h(x)m(t)\,dx\,dt,\qquad
 Lg(y)=\iint m(x)m(t)g(x)(K(x,t;y)+K(t,x;y))\,dx\,dt .
$$
$L$ differentiates gain in the direction $h=mg$. We prove that some $\rho>0$ works for all sufficiently near-elastic profiles, on real radial variations with $\int mg=\int x^2mg=0$:
$$
 \mathcal B(g)=-\tfrac12\int Wg^2+\int g Lg-\int mg\,N_{mg}-Z(mg)\int jg
 \le -\rho\int Wg^2. \tag{7}
$$
At elasticity take the last term to be zero. We need strict dissipation in this form, not just spectral stability of a non-self-adjoint generator.

## Compactness of the gain pairing

Identify density-weighted $L^2$ spaces with $L^2(dx)$ by multiplying by the square root of the weight. The operators $g\mapsto Lg/b$ from $L^2(a)$ to $L^2(b)$ are compact for each fixed profile and converge in these coordinates in operator norm to the elastic one. Equivalently the kernel in ordinary coordinates divides the kernel of $L$ by $\sqrt{a(x)b(y)}$. The following proves both statements.

Let $d\pi=m(x)m(t)(K(x,t;y)+K(t,x;y))\,dx\,dt\,dy$. Its $x$ and $y$ marginals are $2a,2b$. Cauchy–Schwarz bounds the normalized pairing on any restriction by the square root of the product of the two marginal domination constants relative to $a,b$. For inputs $x>R$:

1. Partners $t>\eta x$ cost $o(1)$ by the input marginal bound $2\int_{\eta x}^\infty(x+t)m(t)\,dt/\nu(x)$.
2. For $t\le\eta x$, outputs $y>(1-\delta)x$ cost at most $C\sqrt{\delta+\eta^2}$ by (1) and the input marginal. Outputs $y\le Y$ for fixed $Y$ cost $O(\sqrt{Y/R})$.
3. For $Y<y\le(1-\delta)x$ the restricted output marginal is at most $C\int_{y/(1-\delta)}^\infty m(x)\,dx$. Choose $1<d_1<d_2<1/(1-\delta)$ with $1/d_2>1-c$, uniformly for $c$ near one. Then
$$
 b(y)\ge c_1\int_{d_1y}^{d_2y} m(x)\,dx
 \ge \frac{c_1}{d_2y}\big(U(d_1 y)-U(d_2 y)\big)
$$
for large $y$. For bounded partners, say $t\le1$, the first outgoing interval divided by $x$ has endpoints uniformly approaching $1-c,1$, and $y/(c|C|)$ is bounded below in this interior range. The partners have mass bounded below. Thus the restricted marginal divided by $b(y)$ tends to zero by (4), applied to both ratios with smaller argument $d_1y$. This estimate holds also for each fixed sufficiently near-elastic profile.

First make $\delta,\eta$ small, then $Y,R$ large. These bounds remove the input tail in norm in the joint limit, as well as separately at fixed $\alpha$. For bounded inputs, very large outputs require very large partners, again negligible by the input marginal.

On bounded input and output intervals including zero, $m(x)\asymp x^2$, $b(y)\asymp y^2$. The latter follows near elasticity by $b=a+\zeta j$ and local $C^1$ convergence, at fixed $\alpha$ by smooth positivity of gain away from zero and $j/m\to3$ at zero. Positivity away from zero also follows by the interior-interval argument with partners sufficiently slow. By (1), integration against the partner gives a bound $Cy\int m(t)/t\,dt$ before multiplication by $m(x)$. Thus the normalized kernel is bounded by $C x$. It converges almost everywhere by the sphere formula (interval endpoints are null in $y$), local convergence and a uniform partner tail bound. One may first restrict the partner to a compact interval away from zero using $\int m(t)/t\,dt$ with uniformly small ends. This gives Hilbert–Schmidt convergence on the bounded rectangle, completing the proof.

## Passage to elasticity

With both weights $W$ the gain pairing therefore has the same compactness and norm convergence. Indeed the additional multipliers $\sqrt{a/W},\sqrt{b/W}$ are bounded, converge strongly and can be passed on either side of a compact operator by finite-rank approximation. The loss cross term has this property by $D_1\le x+t$ and the moment bounds. For the last term, $Z(mg)/\zeta$ is bounded on the unit ball by the third moments, Cauchy–Schwarz and the lower bound on $\iint D_3mm$. The dual norm of $\zeta j=b-a$ tends to zero since
$$
 \int (b-a)^2/W\le\int |b-a|\to0 .
$$
Use local convergence and tightness of both marginals from (1) and the moment bounds.

If (7) failed arbitrarily near one with no uniform constant, take unit vectors $\sqrt W g$ with $\mathcal B\ge-o(1)$ along a sequence approaching elasticity. Extract a weak limit $\sqrt{W_1}g_1$. Both moment constraints pass by strong dual convergence using the same tails. The limiting upper bound on the form is
$$
 \mathcal B_1(g_1)-\tfrac12(1-\|g_1\|_{W_1}^2).
$$
At elasticity $b=a$ and the Gaussian collision measure is invariant under exchanging incoming and outgoing data (relative directions are independently uniform at fixed center and relative speed). Hence $\mathcal B_1$ equals minus one quarter the integral of
$(g(v')+g(w')-g(v)-g(w))^2$ against the Gaussian pair times the rate and impact law, with radial notation understood.

For clarity, equality forces an affine function of squared speed. Given the total squared speed $S$, at fixed center and relative lengths the first squared speed varies uniformly on an interval centered at $S/2$. For almost every $S$ these intervals have half-lengths arbitrarily close to $S/2$ on sets of positive conditional measure (center length close to half the relative length). Incoming and outgoing draws are independent there. Thus for $q(z)=g_1(\sqrt z)$, $q(z)+q(S-z)$ is constant almost everywhere on $(0,S)$ by nested overlap. In distributions on the positive quadrant $q(z)+q(w)=C(z+w)$ implies $q'(z)=q'(w)$ by subtracting the two partial derivatives. All functions are locally integrable in the interior. The two constraints kill this affine mode. The limiting upper bound is therefore strictly negative whether or not norm was lost. This proves (7).
