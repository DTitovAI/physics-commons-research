# The sharp local entropy weight for a nearly elastic cooling gas

Denis Titov · Independent researcher · PC-90385

## Claim and inputs

In the normalization and admissible radial class of [PC-90385](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90385), for all $\alpha<1$ sufficiently close to one,
$$
 s_{\rm loc}(\alpha)=\theta(\alpha),\qquad
 \lim_{\alpha\uparrow1}s_{\rm loc}(\alpha)=(\sqrt3-1)/2.
$$
No assertion about the sign at equality is needed or made. This is a local result about instantaneous production in the thermally rescaled equation. It does not assert unrestricted monotonicity or a uniform neighborhood.

The [question and fast-particle argument of Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/granular-entropy-threshold/blob/abef4001a400eac55af997c0e701620991ce6ec5/proof.md) supply the obstruction and the following notation in substance. With $X$ of density $2X$ on $[0,1]$, define
$$
 U=\sqrt{1-c(2-c)X^2},\quad V=cX,\quad
 \Psi(t)=\mathbb E[(U-t)_++(V-t)_+],\quad c=(1+\alpha)/2 .
$$
The two ratios are the outgoing speeds divided by the incident speed when the partner is at rest. $\Psi(t)-(1-t)$ is convex, positive at zero, zero at one with left derivative one, and has a unique interior zero $\theta$. At elasticity the difference is $(1-t)(1-2t-2t^2)/3$, giving the stated limit by continuity. Sections 3–6 of the linked work give positive production arbitrarily close in $d_s$ for $s<\theta$, hence the lower bound. We give a short verification at the end. The issue here is the converse, with no common support bound.

Two parts of this proof are provided separately:

* [Stationary estimates](tails.md) proves (1)–(4), including $\lambda=1/\zeta$ at fixed inelasticity and a joint speed-tail estimate near elasticity.
* [Quadratic estimate](coercivity.md) proves compactness of the gain pairing and (7) on the two-moment tangent space.

We use their notation. In particular $m,a,b,j$ are densities in speed $x$ for $F$, collision loss, collision gain and $\operatorname{div}(vF)$ respectively. Thus $a=\nu m$, $b-a=\zeta j$ and $W=a+b$. Below fix an inelastic profile where (7) holds. Constants may depend on this choice.

## 1. Exact splitting

Put $r=f/F$, $h=m(r-1)$, $m_f=mr$ and write $b_f$ for gain in speed. Set
$$
 \phi(r)=r\log r-r+1,\quad \psi(r)=r-1-\log r,\quad H=\int a\phi(r).
$$
The production is exactly
$$
 P=-H-\int b\psi(r)+\int (b_f-b)\log r
 -\int m N_h r\log r-(\zeta_f-\zeta)\int j(r-1). \tag{8}
$$
Indeed the dilation term is $-\zeta_f\int j(r-1)$ by integration by parts on the compact perturbation. Combine its stationary part with $b\log r-ar\log r$. In particular the change in dilation is retained.

Argue by contradiction along $d_s\to0$, $P>0$, for fixed $s>\theta$. All polynomial weighted $L^1$ norms of $h$ tend to zero and the $m_f$ have a uniformly bounded exponential moment of some positive order. Use a fixed $K_0>2$, put $r_0=\min(r,K_0)$, $g_0=r_0-1$, and $e=m(r-K_0)_+$. Denote by $b_0$ gain from $mr_0$ without renormalizing. The last gain increment is nonnegative and its contribution is bounded above by
$$
 I=\iint e(x)m_f(t)J(x,t)\,dx\,dt,\quad
 J(x,t)=\int(K(x,t;y)+K(t,x;y))\log^+r(y)\,dy . \tag{9}
$$
This counts both placements of the excess and can overcount an excess-excess pair, harmless for this upper bound.

Initially $I=o(1)$. Indeed $J\le C(1+x+t)^2$ by (1),(3) and $\log^+r\le\log^+ m_f+\log^+(1/m)$, with $\int\log^+m_f\le1$ and only an integrable logarithm near zero. On every bounded speed interval $\int\log^+ r\,dy\to0$ by convergence in measure and uniform integrability (use $\log^+ m_f\le C\sqrt{m_f}$). For the clipped part, putting $z=b_0/b\in[0,K_0^2]$ gives
$$
 -\psi(r)+(z-1)\log r\le\phi(z)\le C(z-1)^2. \tag{10}
$$
Cauchy–Schwarz in the gain integral with weight $mmK$ gives $\int b(z-1)^2=o(1)$ from $\int a g_0^2=o(1)$, since $g_0$ is bounded and $\nu\asymp1+x$. The frequency term in (8) is $o(H)+o(1)$ using $r\log r=\phi(r)+r-1$ and $\sup|N_h|/\nu=o(1)$. The dilation correction tends to zero by (3). Thus $P>0$ forces $H\to0$. This step avoids assuming that small $d_s$ controls velocity-weighted entropy on arbitrarily thin peaks.

## 2. Strict saving on the excess

Let $H_E=\int_{\{r>K_0\}}a\phi(r)$. We show for some $q<1$
$$
 I\le q H_E+o(H). \tag{11}
$$
Here and below little-oh refers to the sequence under consideration. We have $\int\nu e\le C H_E$. Set $B=\log(1/H)$, $D(y)=a(y)\phi(r(y))/H$, so $\int D=1$. For $y\ge1$, (3) yields $\phi(r(y))\le C e^{\lambda y-B} D(y)$. The elementary inequality $r\le1+C\sqrt{\phi(r)}+C\phi(r)$ implies
$$
 \log^+ r(y)\le(\lambda y-B)_+ + C\sqrt{D(y)} . \tag{12}
$$
Indeed factor out $\max(1,e^{\lambda y-B})$ and use $\log(1+C u+C u^2)\le C' u$. The integral of the error against either angular kernel in (9) is $O(\sqrt{x+t})$ by (1). For $y<1$ the entire logarithmic integral is bounded uniformly.

Take $t\le x^{1/4}$ for large $x$. With impact axis along $v-w$ the two outgoing speeds differ from $xU,xV$ by at most $2t$, using $||v-w|-x|\le t$. The rate is bounded by $x+t$. Consequently, writing $u=B/(\lambda x)$, $d_x=2x^{-3/4}$,
$$
 \frac{\int m_f(t)J(x,t)\,dt}{\nu(x)}
 \le (1+x^{-3/4})\lambda x\Psi(u-d_x)+o_{x\to\infty}(1). \tag{13}
$$
The error is uniform in the sequence, since larger partners have exponentially small tails against the polynomial bound for $J$. For $x$ in a fixed compact interval the left side tends uniformly to zero by the bounded-interval logarithmic convergence and the same partner estimate.

Choose $\theta<u_0<\min(s,1)$. The region $u<u_0$ costs $o(H)$ in (9). Indeed $x>B/(\lambda u_0)$ there, and $e\le|h|$, so the integral of $C(1+x)^2e$ is $o(e^{-B})$ by the $s\lambda$ weight. For $u\ge u_0$ fix a large $M$ and define
$$
 T(x)=(\lambda x-B-M\log(2+x))_+ .
$$
For some $0<q<1$ the main expression on the right of (13) is at most $qT(x)+o_{x\to\infty}(1)$ uniformly on this region. To see this, $\Psi(v)/(1-v)$ has supremum strictly below one on $[u_0,1)$, since both split speeds have bounded density near one, giving $\Psi(v)\le C(1-v)_+^2$ there and above. Choose $q$ strictly between this supremum and one. On $[u_0,1-\delta]$ use Lipschitz continuity and the order-$x$ margin, for any fixed small $\delta>0$. For $u\ge1-\delta$ use
$$
 (1-u+d_x)_+\le T(x)/(\lambda x)+M\log(2+x)/(\lambda x)+d_x.
$$
Squaring gives a bound $C'\delta T(x)+O((\log x)^2/x+x^{-1/2})$ after multiplication by $(1+x^{-3/4})\lambda x$. Choose $\delta$ small enough. This treats the almost-grazing regime where an additive constant per fast particle would not suffice.

Integrate (13) against $\nu e$, first cutting away bounded $x$, then sending the cut to infinity. All the stated errors cost $o(H)$. Finally $\phi(r)\ge rT-e^T+1$ and (3) imply
$$
 \int \nu e\,T\le H_E+\int_{T>0}a e^T\le H_E+o(H)
$$
by choosing $M$ larger than the polynomial degree of $a e^{\lambda x}$ plus two. Indeed the last integrand is at most $C H(2+x)^{-2}$ on an interval escaping to infinity. This proves (11).

## 3. No loss in passing to the core

Extract weak convergence $g_0/\sqrt H\rightharpoonup g$ in $L^2(a)$, possible by $g_0^2\le C\phi(r)$. The signed densities $h/\sqrt H$ converge against all continuous polynomial-growth tests to $mg$. In fact $|r-1|\le C\sqrt{(1+r)\phi(r)}$ gives uniform integrability of every polynomial tail after this normalization, by the exponential moments. On compact sets the excess has mass $O(H)$. Thus both moment constraints hold for $g$. The loss and dilation corrections divided by $H$ in (8) tend to
$$
 -\int mg N_{mg}-Z(mg)\int jg . \tag{14}
$$
Here $j/m$ is continuous of polynomial growth by (3), and the third-moment double integral for $\zeta_f-\zeta$ has linear term $Z(h)$ and remainder $O(H)$. For the double integrals one can approximate the continuous kernel on bounded rectangles by finite sums of products and remove the tails by the preceding uniform bounds. The error times $\phi$ in the frequency term is $o(H)$.

For clipped gain we have strong convergence
$$
 (z-1)/\sqrt H\ \longrightarrow\ Lg/b\quad\text{in }L^2(b)
$$
by the compactness proved in [the quadratic estimate](coercivity.md). The quadratic remainder before division by $\sqrt H$ has squared norm at most $\iint m(x)m(t)(x+t)g_0(x)^2g_0(t)^2\,dx\,dt=O(H^2)$ by conditional Cauchy–Schwarz. Consequently
$$
 \limsup H^{-1}\int b[-\psi(r)+(z-1)\log r]
 \le -\tfrac12\int b g^2+\int g Lg . \tag{15}
$$
For details first restrict to an interval $[1/N,N]$ where the weights are equivalent and to $|r-1|\le\epsilon<1/2$. There $(r-1)/\sqrt H$ with this indicator has weak limit $g$ on the interval since the removed sets shrink in measure and the clipped sequence is $L^2$ bounded. Expand $\psi$ and the logarithm with errors bounded by $C\epsilon(r-1)^2$ and $C\epsilon|r-1|$ respectively, apply weak lower semicontinuity and the strong convergence. On the excluded part of the interval (10) gives an upper contribution $o(H)$ by strong convergence. Take $\epsilon\downarrow0$ for fixed $N$. Outside the interval the same majorant divided by $H$ has integral tending to zero as $N\to\infty$ after limsup. If $\int b g^2$ were infinite the compact-interval upper bound would tend to minus infinity by Cauchy–Schwarz with $Lg/b\in L^2(b)$, impossible by (8),(11),(14). This proves (15) with $g\in L^2(W)$.

Extract also $H_E/H\to\omega$. Applying the same good-set argument to $\phi$ gives $D_*=\tfrac12\int a g^2\le1-\omega$. Combining (8),(11),(14),(15) and (7),
$$
 0\le\limsup P/H
 \le \mathcal B(g)-1+D_*+q\omega
 \le -\rho\int Wg^2-(1-q)(1-D_*)<0.
$$
The strict inequality holds also for zero weak limit. This contradiction proves the local inequality for every $s>\theta$.

## 4. Lower side, following Zhang and Cui

For completeness take $s<t<\theta$. Add mass $p=e^{-t\lambda R}$ in a smooth radial speed bump of width one at $R$. Add also a smooth speed density $pR^{-2}\chi(x/R)$, with $\chi$ supported in $(t/2,1+\delta)$ and strictly positive on $[t,1+\delta/2]$. Choose $\delta$ so $s(1+\delta)<t$. Correct mass and second moment with two fixed smooth speed bumps away from zero with distinct mean squared speeds, using coefficients $O(pR^2)$. The data are admissible for large $R$, with $d_s\to0$ by (3), since the tail logarithm is $O(R)$ and the bounded-speed correction is uniformly small relative to $m$.

On the main bump $\ell/R\to\lambda(1-t)$ and on $0\le y\le1+\delta/2$ we have $\ell(Ry)/R\ge\lambda(y-t)_+-o(1)$ uniformly by (3) and the pedestal. In the expansion of $P$ around $F$, the stationary terms $\langle Q_F,\ell\rangle+\zeta\int Fv\cdot\nabla\ell$ cancel. The mixed collision term of the main bump with $F$, divided by $pR^2$, therefore has liminf at least $\lambda(\Psi(t)-(1-t))>0$ by the rate and split limits for bounded partners, with large partners removed by exponential tails. The pedestal costs $O(pR)$, the quadratic collision term is $o(pR^2)$ by the mass, first moment and logarithm bounds. For mixed terms with the fixed bumps, outputs can reach the tail support only with partner speed at least $tR/3$, otherwise the logarithms are $O(pR^2)$.

The remaining constant-coefficient drift is $\zeta\int F v\cdot\nabla\psi(r)=-\zeta\int j\psi(r)$. To bound it, we show that the gain-to-density ratio is bounded. For large $y$, (1),(2) and $(xm)' \ge -\nu m/\zeta$ imply $m(x)\le C e^{\lambda(y-x)}m(y)$ for $y/2\le x\le y$. In the integral for $b(y)$ the portion with $x\le y$ and $x\ge y/2$ is thus $O(m(y))$ by $y-x\le\sqrt\kappa\,t$ and $M(\lambda\sqrt\kappa)<\infty$. For $x<y/2$, $x+\sqrt\kappa t\ge y$ yields an exponentially smaller bound by (3). For $x>y$ the uniform angular density bound gives a constant times the remaining tail mass.

Let $A(y)=\int_y^\infty m$. The bounds just proved give $b(y)\le C(m(y)+A(y))$. By (5) with $p=0$,
$$
 y A(y)\le \int_y^\infty b(z)\,dz+\zeta y m(y)
 \le C A(y)+C\int_y^\infty A(z)\,dz+\zeta y m(y).
$$
By (3), $\int_y^\infty A(z)\,dz\le O(\log(2+y))A(y)$, splitting at $y+C'\log(2+y)$ with $C'$ large and using the lower bound on $[y,y+1]$. Thus $A(y)\le C m(y)$ and $b(y)\le C m(y)$. Hence $|j|/m=O(1+y)$ and $0\le\psi(r)\le r-1$ on the tail. The drift costs $O(pR)+O(p^2R^4)$, and the change of dilation costs $O(pR^3)O(pR^2)$ by (8). This proves the lower side and completes the argument.
