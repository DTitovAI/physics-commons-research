# How much can a positive stress spectrum drift between measurements?

**PC-141 · [YM-E2](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E2/) · Conditional partial result**

Two separated stress correlations at distance $a$ fix a unique mass that reproduces their ratio. We use this mass to predict the decay at $\lambda a$, where $\lambda>1$. We prove the following results for the positive scalar stress spectrum.

* The effective mass decreases to the trace threshold. The fractional shortfall of the observed logarithmic decay from the prediction is nonnegative. Summability of these shortfalls detects a positive threshold on a geometrically separated grid precisely when the windows overlap by a uniform factor eventually. At the borderline even exact shortfalls can be summable for a single fixed gapless spectrum.
* The same two inputs give an optimal upper bound on the later trace correlation. Its graph has a straight part and a curved part. In particular the best constant using the mixed correlation alone is strictly smaller at every scale ratio than the energy-only constant in [Sun #7266, Theorem 2(3)](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/1a5a825f38239d9ca9e3ba957b9d0ab9daa94f0a/ym-e2/proof.md).
* Selection of one phase matters. Even unlimited products of both responses, with bounded total marker degree, can miss the difference between zero and positive selected thresholds.

The results use the positive shell representation. No estimate of the sum for the physical Wilson phase is assumed in the analytic bounds or proved here. A positive answer for the trace channel alone would still leave the full mass-gap problem open.

## 1. What is measured

Take one fixed reconstructed phase after the required limits. At Euclidean time separation $a>0$ and zero spatial displacement let
$$
 G(a)=\langle\Theta,\Theta\rangle_a,\qquad
 B(a)=-\langle T_{00},\Theta\rangle_a .
$$
These are centered, separated kernels in the continued Minkowski convention $(+---)$. We use precisely the scalar spectral input of [#6421, Part II, (4)–(5)](https://github.com/DTitovAI/physics-commons-research/blob/c4e6f282f8e5409c86b236bf8ed94d1d1e301125/pc-141-ym-e2-trace/2-tail.md). The trace has nonzero positive squared-mass law $\rho$ on $s=m^2>0$, no additional null or zero-momentum term, and
$$
 G(a)=2\pi\int \frac m a K_1(am)\,d\rho(s),\qquad
 B(a)=\frac{2\pi}{a^2}\int K_2(am)\,d\rho(s).
 \tag{1}
$$
All these integrals are finite at every positive distance. For the stress interpretation assume positive metric, translation spectrum in the forward cone, covariance and conservation as in that work. In particular the scalar part of $T_{00}$ on a massive shell equals $-|\mathbf p|^2\Theta/(3m^2)$. The spin-two part drops out of $B$. The measure $\rho$ is allowed to have atoms or a continuum. Sharpness refers to the class (1), even imposing $\int_{(0,1]}s^{-2}\,d\rho(s)<\infty$. We do not assert that extremal spectra occur in Yang–Mills theory.

Let $M$ be the infimum of the support of the pushforward of $\rho$ by $s\mapsto\sqrt s$. In particular $M=0$ is allowed. Write
$$
 h(x)=x^2 K_2(x),\quad r(x)=xK_1(x)/K_2(x),\quad
 F(a)=a^4 B(a)=\int h(am)\,dw(m),\quad R(a)=G(a)/B(a),
 \tag{2}
$$
where $dw$ is the pushforward of $2\pi s^{-1}d\rho(s)$. Then $R=-aF'/F$ and $F(a)=\int_a^\infty t^3G(t)\,dt$. With probability proportional to $h(am)dw(m)$, write expectation as $\mathbb E_a$. We have $R(a)=\mathbb E_a r(am)$.

The [integrals](https://dlmf.nist.gov/10.32), [derivative rules](https://dlmf.nist.gov/10.29) and [small](https://dlmf.nist.gov/10.30) and [large](https://dlmf.nist.gov/10.40) argument formulas for $K_\nu$ give
$$
 h'=-x^2 K_1,\quad h''-3h'/x=h,\quad
 -xh'/h=r,\quad xr'=4r+r^2-x^2.
$$
In particular $h(0+)=2$, $h(x)\sim\sqrt{\pi/2}\,x^{3/2}e^{-x}$ at infinity. All differentiations of (2) on compact positive $a$ intervals are dominated by using a strictly smaller positive distance for large masses and bounded rescaled derivatives at small masses. Finiteness of $F$ makes $w$ finite near zero.

## 2. A decreasing effective mass

For $0<c\le1$,
$$
 c^2 r(x)\le r(cx)\le c r(x),\qquad
 \frac{x^2}{x+2}<r(x)<x.
 \tag{3}
$$
The last bounds follow from $K_2=K_0+2K_1/x$ and $0<K_0<K_1<K_2$. For the upper scaling inequality, $K_1/K_2$ increases strictly. Indeed it is the expectation of $\cosh v/\cosh(2v)$ under density proportional to $e^{-x\cosh v}\cosh(2v)$ on the positive half-line. Differentiating gives minus the covariance of a strictly decreasing and a strictly increasing function. Thus $r$ has positive derivative and maps $(0,\infty)$ onto itself.

For the other inequality we prove strict concavity of $y\mapsto r(\sqrt y)$. At $x=\sqrt y$ minimize
$$
 \int_1^\infty s^{-3}\big(f'(s)^2+y f(s)^2\big)\,ds,\qquad f(1)=1,
$$
over smooth functions with exponentially decreasing function and derivative. The minimizer is $f(s)=h(xs)/h(x)$. The differential equation $(s^{-3}f')'=y s^{-3} f$ makes the cross term with any admissible difference zero. Integration by parts gives the minimum $-f'(1)=r(x)$. The infimum of affine functions of $y$ is concave. Equality between distinct positive parameters would give a common minimizer, which the equation forbids. Use $r(0+)=0$ for (3).

**Proposition.** The mass $p(a)=r^{-1}(R(a))/a$ decreases to $M$. It is constant exactly for a single mass. At every $a$ it gives the best possible upper bound on $M$ from $G(a),B(a)$ alone in (1).

Indeed $aR'=4R+R^2-\mathbb E_a[(am)^2]$ by the equation for $h$. Thus
$$
 a^2 r'(ap(a))p'(a)=(ap(a))^2-\mathbb E_a[(am)^2]\le0
 \tag{4}
$$
by strict concavity and $r(ap(a))=\mathbb E_a r(am)$. The bound $p(a)\ge M$ follows directly from monotonicity of $r$. One shell of mass $p(a)$ with weight $F(a)/h(ap(a))$ in $w$ attains equality with both measured values.

For the limit, (3) implies $0<p(a)-R(a)/a<2/a$. Therefore $-(\log F)'$ has the same limit as $p$. Also $-\log F(a)/a\to M$. Restricting to positive weight at masses below $M+\epsilon$ gives the upper limit bound by monotonicity of $h$. For the lower bound, $h(x)\le C_\eta e^{-(1-\eta)x}$ and $h(x)\ge c e^{-x}$ for $0<\eta<1$. Compare at a fixed $a_0>0$ and use $m\ge M$ once $(1-\eta)a>a_0$, then let $\eta$ decrease to zero. Averaging the logarithmic derivative proves the claim. This recovers the limit from #6421 with monotone finite-distance control.

## 3. A threshold test from the shortfall in logarithmic decay

Take any fixed $\lambda>1$. The prediction for a single mass fitted at $a$ and the observed logarithmic drop are
$$
 H=\log\frac{h(ap(a))}{h(\lambda ap(a))},\quad
 D=\log\frac{F(a)}{F(\lambda a)},\qquad
 d_\lambda(a)=1-D/H.
 \tag{5}
$$
Only $G(a),B(a),B(\lambda a)$ enter. The prediction uses no spectral cutoff. From (4),
$$
 H=\int_a^{\lambda a} r(tp(a))\frac{dt}{t},\quad
 D=\int_a^{\lambda a} r(tp(t))\frac{dt}{t},\qquad 0\le d_\lambda(a)<1.
$$
The prediction is sharp and equality $d_\lambda=0$ at even one distance requires a single mass under (1).

**Theorem 1.** Let $a_1>0$ and $a_{n+1}/a_n\ge q>1$. The equivalence
$$
 M>0\quad\Longleftrightarrow\quad
 \sum_n d_\lambda(a_n)<\infty
 \tag{6}
$$
holds for every spectrum (1) if and only if $\limsup_n a_{n+1}/a_n<\lambda$. The forward direction always holds on such separated grids. The strict inequality is specific to testing the series of shortfalls. The full data retain other tests, including the limit of $G/(aB)$ along any divergent sequence.

For every $1<L<\lambda$,
$$
 \frac{\lambda-L}{\lambda-1}\left(1-\frac{p(La)}{p(a)}\right)
 \ \le\ d_\lambda(a)\ \le\
 1-\frac{p(\lambda a)^2}{p(a)^2}\ \le\
 2\log\frac{p(a)}{p(\lambda a)} .
 \tag{7}
$$
Indeed the shortfall is the average of $1-r(tp(t))/r(tp(a))$ with weight $r(tp(a))dt/t$. Apply (3) and monotonicity of $p$. The last part $[La,\lambda a]$ carries at least the displayed fraction of the weight because $r(tp(a))/t$ increases. For example $\lambda=4$ and $L=2$ give $2/3$.

The windows have bounded multiplicity, at most $1+\lfloor\log\lambda/\log q\rfloor$ at any point. Summing the last bound in (7) against the positive variation measure $-d\log p$ gives the forward direction. Conversely choose $L<\lambda$ eventually bounding all successive ratios from above. For any sufficiently large $N$ with all the following factors positive we get
$$
 M\ \ge\ p(a_N)\prod_{n\ge N}\left(1-\frac{\lambda-1}{\lambda-L}d_\lambda(a_n)\right).
 \tag{8}
$$
This follows by chaining the first inequality of (7) and taking a limit. A finite sum in (6) ensures a positive product after dropping a finite prefix.

**A one-sided application.** Replace the true shortfalls by certified upper bounds $e_n\ge0$. For instance, use a positive lower bound $D_-$ on the observed log drop and an upper bound $H_+$ on the prediction, giving $e_n=1-D_-/H_+$. With positive simultaneous enclosures one can take
$$
 D_-=\log\frac{B_-(a)}{\lambda^4 B_+(\lambda a)},\qquad
 H_+=\log\frac{h(x_+)}{h(\lambda x_+)},\quad x_+=r^{-1}(G_+(a)/B_-(a)).
$$
The integral for $H$ is increasing in its starting argument. Use $e_n=1$ when no useful lower bound on $D$ is available. If $\sum_{n\ge N}e_n\le S<(\lambda-L)/(\lambda-1)$, a lower bound $p_-(a_N)$ gives
$$
 M\ge p_-(a_N)\left(1-S\frac{\lambda-1}{\lambda-L}\right).
 \tag{9}
$$
For example a uniform tail estimate $e_n\le C2^{-\alpha n}$ with $\alpha>0$ would give a usable $S$ by summing a geometric series. Such control must extend to all later windows. The scale test is homogeneous in a common normalization of $G,B$ at all distances.

## 4. Why windows that just touch can fail

Suppose $\limsup a_{n+1}/a_n\ge\lambda$, allowing unbounded ratios. We construct one countable positive spectrum depending on this grid. Take $\epsilon_j=2^{-j-4}$, $m_j=2^{-j}$ for $j\ge1$, $m_0=1$. Choose a subsequence $n_j$ with $T_j=a_{n_j+1}$ so that
$$
 \lambda a_{n_j}\le(1+\epsilon_j)T_j,\qquad
 T_{j+1}>4\lambda T_j,\qquad
 m_j\epsilon_j T_j\ge 16j^2 .
 \tag{10}
$$
These choices are possible arbitrarily far out. Put $t_j=(1-\epsilon_j)T_j$, $w_0=1$ and define
$$
 w_j=w_{j-1}\frac{h(2m_j t_j)}{h(m_j t_j)},\qquad
 U_j(t)=w_j h(m_j t).
$$
Thus $U_j/U_{j-1}=1$ at $t_j$, and its log derivative in $t$ equals
$(r(2m_j t)-r(m_j t))/t$. It is positive, and at least $m_j/2$ for $m_j t\ge4$ by $x-2<r(x)<x$. Integration from $t_j/2$ to $t_j$ gives $w_j/w_{j-1}\le e^{-m_j t_j/4}$, since the ratio at zero is $w_j/w_{j-1}$. Hence $\sum_j w_j/m_j^2<\infty$. With $\rho$-weights $m_j^2 w_j/(2\pi)$ the spectrum satisfies (1) and the inverse moment at zero, with $M=0$.

On
$$
 I_j=[T_j,(1-2\epsilon_{j+1})T_{j+1}]
$$
we claim $p(t)/m_j=1+O(\eta_j)$ uniformly, where $\eta_j=e^{-8 j^2}$. For $i\le j$ the ratio $U_{i-1}/U_i$ is at most $\eta_j$ there. Indeed $t-t_i\ge \epsilon_j T_j$, $m_i\ge m_j$ and $m_i t_i\ge4$. For $i>j$ compare $U_i/U_{i-1}$ first at $(1-2\epsilon_i)T_i$, then at any earlier time by monotonicity. It is at most $\eta_i$. Multiplication of these bounds gives geometric tails relative to $U_j$. In the numerator of the average of $r$ a shell $k$ steps heavier costs at most $4^k$ by (3). Thus $R(t)/r(m_j t)=1+O(\eta_j)$, which implies the claim by (3).

For each sample starting in $[T_j,T_{j+1})$ except possibly the last, the window lies in $I_j$ once $j$ is large. In fact $\lambda a_{n_{j+1}-1}\le(1+\epsilon_{j+1})T_{j+1}/q$. By (7), bounded multiplicity and the total variation of $\log p$ on $I_j$, all such terms sum to $O(\eta_j)$, independent of their number.

The last sample starts at $a_{n_{j+1}}\le T_{j+1}/q$, also in $I_j$. Its shortfall on the part inside $I_j$ is $O(\eta_j)$ by (3). The remaining part has logarithmic length at most
$\log((1+\epsilon_{j+1})/(1-2\epsilon_{j+1}))$. Its relative weight is $O_\lambda(\epsilon_{j+1})$, since $r(\lambda x)\le\lambda^2r(x)$ and $H\ge(\lambda-1)r(ap(a))$. This proves summability, completing (6). In particular the grid $a_n=2^n$ with $\lambda=2$ can fail even though $[a_n,2a_n]$ cover the entire tail.

## 5. The best upper bound for the next trace reading

There is a different extremal problem at the same two inputs. At fixed $a>0$ and $\lambda>1$ write
$$
 b=B(a)/G(a),\qquad b(x)=1/r(x),\qquad
 k_\lambda(b(x))=\frac{K_1(\lambda x)}{\lambda K_1(x)},\qquad
 C_\lambda=\max_{x>0}\frac{xK_1(\lambda x)}{\lambda K_2(x)} .
$$
The argument $x$ is dimensionless. Let $b_*$ be the point where $k_\lambda(b)/b$ is largest.

**Theorem 2.** The maximizer is unique. Given $G(a)$ and $B(a)$, the exact supremum of $G(\lambda a)/G(a)$ in (1) is
$$
 U_\lambda(b)=
 \begin{cases}
 C_\lambda b & 0<b\le b_*,\\
 k_\lambda(b)& b\ge b_* .
 \end{cases}
 \tag{11}
$$
For $b\ge b_*$ the unique extremal law is a single mass. For $b<b_*$ a sequence of two-mass laws approaches the bound and no law attains it. In particular $C_\lambda$ is the best coefficient in $G(\lambda a)\le C_\lambda B(a)$.

**Proof.** Normalize the contribution of each shell to $G(a)$ to obtain a probability law. The two quantities being averaged are $b(x)$ and $k_\lambda(b(x))$. Conversely any finite probability law on $x>0$ can be realized with the specified $G(a)>0$ by undoing this positive tilt. The map $x\mapsto b(x)$ decreases from infinity to zero. The curve $k=k_\lambda$ increases strictly from zero to $1/\lambda^2$ and $k(b)/b$ tends to zero at both ends. The endpoint claims follow from the Bessel limits. For strict monotonicity, use the probability weight proportional to
$$
 e^{-u-x^2/(4u)}\,du,\quad u>0 .
$$
Its integral before normalization is $xK_1(x)$. With $q_0=\lambda^2-1$ the two expectations are
$$
 b(x)=\mathbb E\frac{u+1}{2u^2},\qquad
 k(b(x))=\mathbb E e^{-q_0u}.
 \tag{12}
$$
Indeed substitution in the Bessel integral gives the second equality. Integrating the shell ratio $G(ta)/G(a)$ against $t^3dt$ on $[1,\infty)$ gives the first. Both expectations decrease strictly in $x^2/4$, since their derivatives equal minus the covariances with $1/u$. The covariances are strictly positive, so $k'(b)>0$.

For any $c>0,d\ge0$, the equation $k(b)=cb+d$ has at most two roots counting multiplicity. Clear the positive normalization in (12). The signed integrand apart from the weight is
$$
 A(u)=e^{-q_0u}-c(u+1)/(2u^2)-d.
$$
It has at most two sign changes. In the variable $\log u$ the logarithm of
$u^2 e^{-q_0u}/(d u^2+c(u+1)/2)$ is strictly concave, since the logarithm of a sum of positive exponentials of affine functions is convex. To see directly that the transform retains the root bound, put $v=x^2/4$. For every sign change at $u_i$ apply $\partial_v+1/u_i$ once to the integral. This multiplies its integrand by $1/u_i-1/u$. The final integral has a strict fixed sign. Each operation loses at most one zero counting multiplicity by Rolle's theorem after multiplication by $e^{v/u_i}$. The integrals are analytic for $v>0$, and the change of variable to $b$ has nonzero derivative. This proves the bound.

The ratio $k(b)/b$ has a positive interior maximum. Two maximizers would give two double contacts with the same line through zero. Every horizontal level strictly between zero and the maximum has exactly two crossings, one on each side, by the endpoints and the root bound. In particular the ratio decreases strictly to the right of the maximum. At every $b\ge b_*$ the tangent has positive slope and nonnegative intercept. Its double contact uses up the root budget. Since the line is above the bounded curve at infinity it majorizes the curve everywhere and touches only once. For $b<b_*$ use the line through zero and the contact. Averaging these majorants proves (11), including the equality conditions. Below contact, take the two abscissae $b_*$ and $\epsilon<b$, with probability $(b-\epsilon)/(b_*-\epsilon)$ on the former. Send $\epsilon$ to zero. This keeps the two input readings fixed.

### Comparison and application

The energy-based supremum in [#7266, Theorem 2(3)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7266) is
$$
 A_\lambda=\sup_{v>0}\frac{v^4e^{-(\lambda-1)v}}{6+6v+3v^2+v^3}.
$$
We have $C_\lambda<A_\lambda$ for every $\lambda>1$. Indeed on a shell of mass $m$ the energy law for $G$ has density proportional to $\sqrt{E^2-m^2}$ on $E>m$. For $v=aE$, the multiplier for $B(a)$ is
$\int_1^\infty t^3e^{-tv}dt=e^{-v}(6+6v+3v^2+v^3)/v^4$.
The quotient of the shell readings $G(\lambda a)/B(a)$ is therefore a positive weighted average of the displayed energy function on a half-line, strictly below its supremum. The maximum over shells is attained at a finite positive $x$, so strictness survives maximization. This comparison uses precisely the same input $B(a)$. The optimal bound involving the different input $P(a)$ in #7266 is a separate result.

At $\lambda=2$, [integer enclosures](review.md) give
$$
 0.05179<C_2<0.05187,\qquad A_2>0.05865,\qquad C_2<0.885 A_2.
$$
Thus the reduction exceeds 11.5 percent, before any improvement from also using $G(a)$. The decimal comparison is separate from the proof for all $\lambda$.

Furthermore
$$
 \lim_{\lambda\to\infty}\lambda^4 C_\lambda
 =\frac12\max_{y>0} y^3 K_1(y)<\frac{128}{3e^4}.
 \tag{13}
$$
Put $y=\lambda x$. The expression being maximized becomes $y^3K_1(y)/h(y/\lambda)$. Its convergence is uniform on compact $y$ intervals in $(0,\infty)$. Since $h(x)e^x$ increases from 2 by (3), the envelope $y^3 K_1(y)e^{y/2}/2$ for $\lambda\ge2$ tends to zero at both ends. For strictness write $yK_1(y)=\int_y^\infty e^{-v}\sqrt{v^2-y^2}\,dv$ and $\int_y^\infty 6v^{-4}\sqrt{v^2-y^2}\,dv=2/y^2$ by substitution. Thus $y^3K_1(y)/2$ is an average of $v^4 e^{-v}/6$, strictly below the maximum at 4, and the left maximum is attained.

For a nonnegative nonzero compact smearing $f$ supported at times $\tau\ge\tau_*>0$, let $D_f$ be the maximum Euclidean distance between its reflected and original supports. Assume the radial separated trace kernel of the reconstruction. For its centered reflected pair $G_f(t)$ with additional time separation $t$, use $\lambda=(t+2\tau_*)/a>1$ to obtain
$$
 0\le \frac{G_f(t)}{G_f(0)}
 \le \min\left(1,\frac{G(a)U_\lambda(B(a)/G(a))}{G(D_f)}\right).
$$
The numerator uses monotonicity of the radial kernel, the denominator is at least $G(D_f)(\int f)^2$, and the bound by one follows from the positive contraction. Optimality in (11) refers to point readings. This fixed-$a$ bound alone yields no exponential threshold.

## 6. A limit of mixed-phase information

Here is why (5) requires a justified phase selection. For any integer marker degree budget $l\ge0$, let $z=\cos\theta$ with uniform angle on a full period. Select $z=0$. Pick an even $N>l$ and put
$$
 w_\pm(z)=\tfrac12(1\pm(-1)^{N/2} T_N(z)).
$$
Use these as the fractions of a light law in mixtures with a heavy law, mixing $\rho$ linearly. Each family is continuous and nonnegative. For every polynomial $P$ of degree at most $l$ and every bounded measurable function $J$ of the joint readings of $G,B$ at any finite collection of positive times, both families give exactly the same
$$
 \mathbb E[P(z)J(G,B)].
$$
In fact $J$ depends only on the light fraction. Averaging over the $N$ rotations by multiples of $2\pi/N$ leaves only the constant Fourier term of $P(\cos\theta)$. A further shift by $\pi/N$ exchanges the two fractions. The argument includes products of arbitrary order in the responses of the same phase. The total marker degree is bounded. No access to a label-conditioned oracle is assumed.

Yet at the selected point $w_+(0)=1$ and $w_-(0)=0$. Two distinct positive shell masses already give different selected thresholds. For a difference in positivity take heavy mass one and the light law with masses $2^{-j}$ and $\rho$-weights $2^{-6j}$ for $j\ge1$. Its inverse moment is finite and its edge is zero. With $N=4$ the fractions are $4z^2(1-z^2)$ and its complement. All means and cross products needed after projecting both responses off $z^2$ agree, because the projection uses their marker moments through degree two and the common fourth moment of the marker alone. The first mixed linear moment that can distinguish these two polynomials has degree four. This extends the single extrapolation warning in [#9980](https://github.com/OpenRSI-Foundation/physics-commons/issues/9980) to the joint law under the stated marker restriction. In [#9992](https://github.com/OpenRSI-Foundation/physics-commons/issues/9992) a small residual certifies a lower bound under its assumptions. Here the same residual data can give an inconclusive bound in both models.

## 7. Scope for YM-E2

A proved bound of the type (9), on a single specified phase with (1), excludes $s<M^2$ in the centered trace measure and hence excludes energies in $[0,M)$ for every trace smearing by the forward shell spectrum. There is no additional zero component under the assumptions. We have not proved summability, even the weaker positive-threshold milestone, for the physical four-dimensional $SU(2)$ phase. Neither finite data nor the derived shape bounds alone imply it. The counterexamples concern abstract positive stress spectra. They are not counterexamples to the Yang–Mills conjecture. The full complement of the vacuum can contain channels invisible to the trace.

