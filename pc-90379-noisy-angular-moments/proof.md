# Sharp hidden growth with exponentially accurate raw moments

Denis Titov · Independent researcher · PC-90379

## Result and provenance

In the precise [two-species problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90379), let $u=1/3$, $k=7/2$, $\coth Z-1/Z=u$, $A=Z/(2\sinh Z)$ and $f_\pm(x)=A e^{\pm Zx}$. Define
$$
 H=\int_{-1}^1\frac{f_+(v)-f_-(v)}{v}\,dv,\qquad
 \lambda_*=\operatorname{arsinh}\frac{2\pi A}{k-H}.
$$
Let $s$ be the unique number in $(0,1)$ satisfying
$$
 \frac{s}{2}\int_0^1\sqrt{\frac{1-t}{t}}\frac{dt}{\sqrt{1-s^2t^2}}
 =\alpha,\qquad \alpha=\tfrac12\log 2 .
$$
Then the supremum in the question, allowing both polarizations and arbitrary real parts, satisfies
$$
 \boxed{\displaystyle\lim_{N\to\infty} N B_N=\frac{k\lambda_*}{s}\in(10.17919,10.17920).}
$$
It is enough for the lower bound to use reflected absolutely continuous distributions and purely imaginary longitudinal roots. Every asymptotically extremizing root sequence is eventually longitudinal with real part tending to zero.

The starting point is Zhang and Cui's [proposal #3394](https://github.com/OpenRSI-Foundation/physics-commons/issues/3394) and [pinned derivation, §§3, 8–16](https://github.com/DelicateNorman/fast-flavor-moment-precision/blob/f7ec63ec9f5395b953ee5b48709e9587a208f6e9/proof.md). They give the response reduction, reference gap, positivity disk method, Poisson modulation and exact-data constant, and bound the noisy coefficient between 10.05169 and 11.28002. I include the necessary arguments to specify where the new bound enters. The ingredient that matches the two sides is the joint degree and coefficient constraint in [potential.md](potential.md), with its local compensation lemma. This is the growing-order problem with the specified errors. The separate six-moment optimization is outside the claim.

## 1. Response and reference

Write $z=\omega/k=x+iy$, $y>0$, $c=1+2u/k$, $G=p_+-p_-$, $g=f_+-f_-$, and $S_p(z)=\int(z-v)^{-1}dp(v)$, identifying densities with measures. The exact masses and means give $I_0=S_G/k$, $I_1=zI_0$, $I_2=z^2I_0-2u/k$. The two determinants become
$$
 D_\parallel=1+\frac1k\int\frac{c-v^2}{z-v}\,dG,\qquad
 D_\perp=1-\frac1{2k}\int\frac{1-v^2}{z-v}\,dG .
$$
Consequently all roots have distance at most $2c/k$ from $J=[-1,1]$, and their targets for $S_G$ are respectively
$$
 T_\parallel=-kc/(c-z^2),\qquad T_\perp=(2k-2u)/(1-z^2).
$$

For the reference write $g(v)=v B(v^2)$ with $B(t)=2A\sum_{j\ge0} Z^{2j+1}t^j/(2j+1)!$. We have $Z<1.08$, $0<B\le B(1)=Z$, $H\le2Z<k$, $0\le B'<B(0)$ on $[0,1]$. For the derivative, the first term relative to $B(0)$ is $Z^2/6$, and successive ratios at one are at most $2Z^2/20$. Pairing signs in the integrals gives positive numerator weights $2v(c-v^2)g(v)$ or $2v(1-v^2)g(v)$ on $(0,1)$ over $z^2-v^2$, with the displayed prefactors. If $xy\ne0$ the imaginary parts are nonzero. On the positive imaginary axis the longitudinal determinant is at least $1-(cH-2u)/k=c(1-H/k)>0$, and the transverse at least one. Outside $J$ on the real axis the former exceeds one and the latter is at least $1-u/k>0$. At the endpoints $S_g$ diverges logarithmically and $(1-z^2)S_g\to0$, so the longitudinal determinant diverges and the transverse tends to $1-u/k$.

For $-1<x<1$, $S_g(x+i0)=P(x)-i\pi g(x)$ with $P$ the principal value. These limits and the endpoint assertions follow by subtracting the analytic numerator value $g(z)$ and integrating the constant term. Subtracting inside the principal value gives
$$
 P(x)+H=x B(x^2)\log\frac{1+x}{1-x}
 -2x^2\int_0^1\frac{B(v^2)-B(x^2)}{v^2-x^2}\,dv .
$$
The integrand is between zero and $B(0)$, and the first factor $x\log((1+x)/(1-x))$ lies between $2x^2$ and $2x^2/(1-x^2)$. Therefore
$$
 -H\le P(x)\le -H+2Z x^2/(1-x^2),\qquad
 |T_j(x)-P(x)|\ge k-H . \tag{1}
$$
Indeed $T_\parallel(x)\le-k$ and $2k-2u>\max(2Z,k)$. Only the longitudinal target at zero has equality.

## 2. Exponential rate off the interval

Let $p$ denote either positive species and $f$ its reference. The first three moments match exactly, and the others through $N$ differ by at most $e^{-\alpha N}$. For the polynomials of (C) in [the appendix](potential.md), use
$$
 P_N(z)(S_p-S_f)(z)=
 \int\frac{P_N(v)}{z-v}\,d(p-f)(v)+
 \int\frac{P_N(z)-P_N(v)}{z-v}\,d(p-f)(v).
$$
On a compact set off $K$ inside $|z|\le R$ with $R\ge1$, the first term is $e^{o(N)}$ or smaller in magnitude. Each coefficient of $P_N$ has modulus at most $e^{\alpha N+o(N)}$ by Cauchy. Expanding the difference quotient term by term bounds the other integral by $N^2 R^N e^{o(N)}$. We may remove the $R^N$ loss even for $z$ just beyond the two endpoints, as follows.

For $|z|>1$, expand the difference quotient against the signed moments $m_j$ of $p-f$. In the region $|z|>1+\epsilon$ the low powers of $v$ by themselves contribute at most $C_\epsilon e^{-\alpha N}$ to $S_p-S_f$. Subtract their full Laurent sum $\sum_{j=0}^{N-1} m_j z^{-j-1}$ from the transform. After multiplication by $P_N$ its nonnegative Laurent powers cancel the entire difference quotient integral, and the remaining negative powers cost at most $N^2 e^{o(N)}$ for $|z|\ge1$. This works up to $|z|=1$ with the unsubtracted low sum bounded by $N e^{-\alpha N}$. Hence on every compact set off $K$ where $V<\alpha$,
$$
            |S_p(z)-S_f(z)|\le e^{-N V(z)+o(N)} . \tag{2}
$$
For $|z|\le1$ simply use $R=1$ for the coefficient estimate. All remainders are uniform over the admissible measures.

## 3. The boundary scale

Let $w$ be the root of $w+w^{-1}=2z$ inside the unit circle and $\sigma=(w^{-1}-w)/2$. For $y>0$ write $w=e^{-\tau-i\theta}$, $0<\theta<\pi$. Then $y=\sinh\tau\sin\theta$, $\sigma=\sinh\tau\cos\theta+i\cosh\tau\sin\theta$. Split the measure equally between the two angles with cosine $v$. Averaging $(1+w e^{it})/(1-w e^{it})$ over this lift gives $C_p=\sigma S_p$ with nonnegative real part. The reference lift has density $F(t)=\pi|\sin t| f(\cos t)$ with respect to $dt/(2\pi)$.

Choose a fixed even trigonometric polynomial $P_0>F$, uniformly as close as desired. Add the density $P_0-F$ to the unknown lift. Let $C$ be the resulting analytic transform and $D$ the polynomial transform of $P_0$. Then $C-D=\sigma(S_p-S_f)$, and $\operatorname{Re}D=P_0$ on the circle. With $D^*(w)=\overline{D(1/\bar w)}$ put
$$
                 B_w=\frac{C-D}{C+D^*}.
$$
On a fixed annulus $r_0\le|w|<1$ sufficiently near the boundary, $\operatorname{Re}D^*$ and $\operatorname{Re}D$ have positive uniform lower bounds. The outer boundary limsup of $|B_w|$ is at most one, since $|C-D|\le |C+\overline D|$ and $D^*-\overline D$ tends uniformly to zero. No boundary density for $p$ is required.

The pullback $V(z(w))$ is harmonic on this annulus and zero on its outer boundary. Indeed all contact arcs are a positive distance from $J$, and we choose the annulus close enough that $V<\alpha$ there. Its inner boundary maps to a fixed ellipse off $K$. By (2) and the maximum principle for $\log|B_w|+N V(z(w))$,
$$
              |B_w|\le \exp\{-N V(z(w))+o(N)\tau\}. \tag{3}
$$
Here the harmonic weight of the inner circle is $\tau/\log(1/r_0)$. In particular subexponential losses in (C) cost $o(1)$ in the exponent at distance $O(1/N)$ in $\tau$.

The pullback is bounded below by a positive constant times $\tau$. To see this, $V$ is positive off $K$ by the minimum principle and strict positivity away from the real diameter inside the disk (its other boundary values are nonnegative and somewhere positive). The slit and two disjoint arcs have connected complement. Compare with the harmonic function proportional to $\tau$ using the minimum on the inner circle. At an interior limit $z\to x_0\in(-1,1)$, $V(z)/y\to d(x_0)$ by (A).

## 4. Universal upper bound

Take any sequence of roots with $Ny$ bounded below by a positive constant and pass to subsequences. Fixed moments converge, hence both species converge weakly by polynomial density. Off $J$ their transforms converge locally uniformly. Section 1 forces $z\to x_0\in J$, $\tau\to0$. Then $N\tau$ is bounded away from zero and (3) bounds $|B_w|$ away from one. Use
$$
               S_p-S_f=(D+D^*)B_w/(\sigma(1-B_w)).
$$
At an endpoint, $|\sigma|\to0$ and $N\tau\ge Ny/(2|\sigma|)$ eventually. The exponential bound in (3) forces $S_p-S_f\to0$, impossible by the endpoint determinants. At an interior point $Ny\to\infty$ likewise contradicts (1). Pass to a subsequence with $Ny\to l>0$ finite and let $\lambda=d(x_0) l$.

Now $\limsup |B_w|\le e^{-\lambda}$. The map $b\mapsto b/(1-b)$ takes a disk of radius $R<1$ centered at zero to a disk of center $R^2/(1-R^2)$ and radius $R/(1-R^2)$. Since $\sigma\to i\sqrt{1-x_0^2}$ and $D+D^*\to 2P_0(\arccos x_0)$, letting the polynomial majorant tend to $F$ bounds the cluster values of $S_p-S_f$ by a disk of center $-i\pi f(x_0)(\coth\lambda-1)$ and radius $\pi f(x_0)/\sinh\lambda$. Subtract the two disks, add the reference limit and use that the target is real. At $x_0$ we obtain
$$
 (T_j-P)^2\sinh^2\lambda+\pi^2g^2\cosh^2\lambda
 \le\pi^2(f_++f_-)^2 .
$$
As $f_+f_-=A^2$, (1) gives $\lambda\le\lambda_*$. Thus $k l\le k\lambda_*/s$, with equality requiring $x_0=0$ and the longitudinal target. This subsequence argument applies also to roots approaching the suprema with $o(1/N)$ errors.

## 5. Positive measures attaining the limiting rate

Fix $b>s$, $0<\lambda<\lambda_*$ and test $z=i\lambda/(bN)$. For the positive species use density $f_++h_N+e_N$ from §3 of [potential.md](potential.md) with $f=f_+$. Before adding $e_N$ this is bounded below by $\min_J f_+\,(1-\rho)/(1+\rho)>0$. Thus for fixed $\rho<1$ and all sufficiently large $N$ the density is positive, normalized, and satisfies every error and equality constraint. Use its reflection for the negative species.

In the response, $e_N$ costs at most $2\|e_N\|_\infty/y=o(1)$. For each positive harmonic $\ell$ of the modulation, move the integral over $[-r,r]$ to the upper rectangle as in the appendix. The pole of $(z-v)^{-1}$ gives $-2\pi i\chi(z) f_+(z)e^{-\ell\lambda}$, using the polynomial continuation. The horizontal remainder is exponentially small and the verticals are $O(N^{-7})$ uniformly, since the denominator there is separated from zero. Negative harmonics give no pole. With $B=\rho e^{i\phi-\lambda}$ the positive-species change tends to $-2\pi i A B/(1-B)$. Reflection gives $S_G=2\operatorname{Re} S_{p_+}$ at this trial, so the total change tends to $4\pi A\operatorname{Im}(B/(1-B))$.

By the disk formula its minimum over phases approaches $-2\pi A/\sinh\lambda$ as $\rho\uparrow1$. This is strictly below $-(k-H)$. Choose fixed $\rho,\phi$ with strict overshoot. The reference tends to $-H$ and the longitudinal target tends to $-k$. For all sufficiently large $N$ a convex mixture of this admissible pair with the reference therefore attains the target exactly at the trial frequency. It remains admissible. This yields $\liminf N B_N\ge k\lambda/b$. Send $\lambda$ up to $\lambda_*$ and $b$ down to $s$.

The rational enclosure and its derivation are in [the numerical note](enclosure.md). Neither discretization of the velocities nor empirical root finding is used in the proof.
