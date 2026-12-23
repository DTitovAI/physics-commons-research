# Stationary system, spectral positivity and the small-viscosity transition

These are theorems about the scalar equations derived [coefficientwise](proof.md). All parameters are real with $s=g^2\ge0$, $F(x)=\int e^{-k^2x}\sigma(dk)$ for a nonzero finite measure supported away from zero and infinity, and initially $\nu>0$. The lag is $a\ge0$. The backwards time from the earlier observation is $z$. Write
$$
 K_a f(z)=\int_0^\infty \min(z,v)(a+\min(z,v))f(v)\,dv .
$$
The remote-start form of (1) is
$$
\begin{split}
 H(z)&=\int_0^z(z-y)\int_y^\infty F(\Phi(v))\,dv\,dy,\\
 Q_{a,\lambda}(z)&=\lambda+\nu(2z+a)+s[H(z)+H(z+a)-K_a F(Q_{a,\lambda})(z)],\\
 \Phi&=Q_{0,0},\quad C(a,\lambda)=\int_0^\infty F(Q_{a,\lambda}(z))\,dz,\\
 G(a;k)&=\exp(-k^2[\nu a+s H(a)]) .
\end{split}                                                             \tag{S}
$$
Indeed a one-trunk covariance at duration difference $y$ is the integral from $y$ to infinity. In the cross term the two lengths to the branching time are $\min(z,v)$ and $a+\min(z,v)$.

## 1. A real branch at every coupling

Differentiate $2H-K_0 F(\Phi)$ once. The two tail integrals cancel, leaving $2\int_0^z vF(\Phi(v))\,dv$. Therefore
$$
 \Phi''(z)=2s z F(\Phi(z)),\qquad \Phi(0)=0,\quad \Phi'(0)=2\nu.            \tag{3}
$$
The initial value problem has a unique global nonnegative solution bounded below by $2\nu z$ with bounded slope. It recovers the integral identity by integration. At $\nu=0,s>0$ the slope is positive at any positive time, again giving an eventual linear lower bound, exponential tails and bounded slope. These bounds are uniform as $\nu\downarrow0$ at fixed $s>0$ by continuous dependence on $[0,1]$ and convexity.

Put $D=Q_{a,\lambda}-\Phi$. Since $K_a F(\Phi)=K_0 F(\Phi)+a H'$,
$$
 D=B+sK_a [F(\Phi)-F(\Phi+D)],\qquad
 B=\lambda+\nu a+s[H(z+a)-H(z)-aH'(z)].                                \tag{4}
$$
Here $B$ is bounded and $B\ge\lambda+\nu a$ by convexity. Iteration from $B$ increases to a bounded solution by domination with $B+s K_a F(\Phi)$. For $\lambda+\nu a>0$ this is the unique nonnegative solution. In fact the bracket is increasing and concave in $D$ with value zero at zero. If the supremum ratio of two positive solutions is $c>1$, substitution bounds the first by $c$ times the second minus $(c-1)\inf B$, contradicting the supremum since the second is bounded.

Write $w_\nu=\Phi'$ and $m_\nu=-F'(\Phi)$. Integration by parts gives
$$
 w_\nu=2\nu+s K_0(m_\nu w_\nu).                                         \tag{5}
$$
At $a=\lambda=0$ and $\nu>0$ the linearized map has norm at most $1-2\nu/\sup w_\nu<1$ in sup norm weighted by $w_\nu$. Concavity then gives uniqueness of $D=0$. At a positive baseline the derivative of (4) has norm at most $1-\inf B/\sup D$ in sup norm weighted by $D$, by concavity.

For fixed $\nu>0$ this branch is locally analytic in $s$ at every $s\ge0$. For (3) use its twice-integrated equation in the norm $\sup_z |\Phi(z)|/(1+z)$. In a small complex ball the eventual real linear lower bound persists, so derivatives of $F$ have exponential domination. The Volterra linearization has iterated operator bounds $C^j/j!$, by the ordered integral of $C v(1+v)|F'(\Phi(v))|$, an integrable function. The analytic implicit function theorem applies. In (4) use bounded continuous functions with the weights just given. The integrals again have exponential domination, and the derivative has norm below one. The same argument allows differentiation in $\lambda$ at zero lag. Thus this branch continues the **limiting coefficients** along the positive axis. This argument supplies no analyticity domain uniform in dimension for Navier–Stokes solutions.

## 2. A positive equal-time spectrum and a balance test

At zero lag the iterates for $D$ start at $\lambda$. At each $z$ they have the form
$$
 \lambda+\int_{(0,\infty)}(1-e^{-\lambda x})\rho_z(dx)
$$
with a finite positive measure. Indeed $e^{-k^2 D}$ is a probability transform by the exponential series (a shift plus compound Poisson sum). Thus $F(\Phi)-F(\Phi+D)$ is a positive mixture of terms $1-e^{-\lambda x}$. Integrating with the nonnegative kernel preserves this representation and the masses are bounded by $s K_0 F(\Phi)$. Consequently the iterated $C(0,\lambda)$ are transforms of positive measures with total mass $C(0,0)$. Continuity at zero, proved above or below at $\nu=0$, gives a positive limiting measure $\mu_\nu$ by the Laplace continuity theorem. Its variable is squared radius. This establishes equal-time spectral positivity, without a claim of constructing a full random Navier–Stokes process at arbitrary coupling.

Differentiating (4) gives $\partial_\lambda D|_{0}=w_\nu/(2\nu)$ for $\nu>0$ by (5). Hence
$$
 -\partial_\lambda C(0,0)=\frac1{2\nu}\int_0^\infty m_\nu w_\nu\,dz
                        =\frac{F(0)}{2\nu}.
$$
The viscosity loss of kinetic energy per component equals the noise input $F(0)/2$.

## 3. Joint small-viscosity and small-separation law for this model

Fix $s>0$, set $a=0$ and let
$$
 x=\frac{C(0,0)-C(0,\lambda)}{F(0)},\qquad
 A=\frac{1}{2 F(0)}\int_0^\infty w_0^3 F''(\Phi_0)\,dz>0 ,
$$
where subscript zero means the inviscid solution of (3). As $\nu\ge0$ and $\lambda>0$ tend jointly to zero,
$$
                 \lambda=2\nu x+(A+o(1))x^2 .                           \tag{6}
$$
This includes the sensitivity $x\sim\sqrt{\lambda/A}$ at zero viscosity. It concerns the order of limits of the scalar model only.

For the proof let $R=F(\Phi)-F(\Phi+D)$. Multiply (4) by $m_\nu w_\nu$, integrate, and use symmetry of $K_0$ and (5). This gives the exact identity
$$
 \lambda F(0)=2\nu\int R+
     \int w_\nu(m_\nu D-R).                                             \tag{7}
$$
Both terms are nonnegative, and the integrand in the second is strictly positive at $z>0$ whenever $D(z)>0$. Thus even at $\nu=\lambda=0$ the only bounded nonnegative solution is zero.

To justify uniform asymptotics, write $M=\|D\|_\infty$. The kernels on the right of (4) give a relatively compact family on the compactified half-line. Indeed on compact intervals the kernels are equicontinuous after integration, and for large $z$ the error from replacing $\min(z,v)^2$ by $v^2$ is bounded by an exponentially small tail independent of small $\nu$. Every subsequential limit at the origin solves the zero-baseline equation. Hence $M\to0$, also proving continuity used for the spectrum. By (7) and Taylor bounds, $\lambda/M=O(\nu+M)$. The normalized profiles $D/M$ satisfy the same compactness bounds since $R/M\le m_\nu$. Every limit $h$ has norm one and obeys
$$
                         h=sK_0(m_0 h).
$$
Its positive eigenfunction is unique up to multiplication. In fact $w_0>0$ on $(0,\infty)$ obeys the same equation, and the integral
$$
 \iint \min(z,v)^2 m_0(z)m_0(v)w_0(z)w_0(v)
 \left(\frac{h(z)}{w_0(z)}-\frac{h(v)}{w_0(v)}\right)^2 dz\,dv
$$
vanishes by expansion and the two equations. Both square terms are integrable by the equation for $w_0$. Thus $D/M\to w_0/\|w_0\|_\infty$. Since $\int m_0 w_0=F(0)$, dominated convergence gives $x/M\to1/\|w_0\|_\infty$. The quadratic term in (7) divided by $x^2$ now tends to $A F(0)$ by Taylor expansion with exponential domination, proving (6).

In particular the inviscid **model** has cumulative trace spectrum
$$
 \mu_0((K^2,\infty))\sim \frac{F(0)}{\sqrt{\pi A}\,K}
 \quad(K\to\infty)
$$
by the [Laplace tail Tauberian theorem, Theorem 23](https://web.stanford.edu/~lindrew/PIMS-percolation.pdf#page=10) applied to the normalized measure. This conclusion is about a cumulative tail. It neither presupposes a spectral density nor identifies the inertial-range exponent of a physical finite-dimensional fluid.
