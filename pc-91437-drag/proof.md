# The deepest fall in a near-critical two-summit drag law

## 1. Result

PC-91437 [1] asks for three peaks in the sense of five ordered inverse speeds with alternating strict comparisons. **Yes.** Explicit existence is already known [2], as is a family approaching a single harmonic [3]. We study the size of the second dip in the latter construction. The question here is how far the drag can fall if **both** comparison speeds can move, including when the first-order dip has disappeared.

Use the probability pressure model of [1] on the circle,
$$
 b(x)=\cos(2x)+c\cos x+s\sin x,\quad
 G(x)=2\sum_{n\ge1}\sin(nx)/n^2,\quad
 b-eG*\mu_e\le\int b\,d\mu_e,\qquad D(e)=\int b'\,d\mu_e.
$$
Here $e$ is inverse speed in the units of [1]. All choices of $e$ in a comparison use one fixed bed. No hypothesis on the topology of the contact set is added.

Take $T\to\infty$ and let $a$ vary in $[1/10,1]$, including with $T$. Use the parametrization in [3, §2],
$$
 \begin{gathered}
 E=8\exp((1-T)/2),\qquad
 \alpha=\arcsin(s/4),\qquad g=-G(-\pi+2\alpha),\qquad K=-2\log 2,\\
 8g=E(T^2+1+aT),\qquad 16c\cos\alpha=-aE^2T.
 \end{gathered} \tag{1}
$$
All logarithms are natural. Since $G'=-2\log(2|\sin(x/2)|)$ away from zero, $g(0)=0$ and $g'(0)=\log 2$ as a function of $s$. There is a unique small positive solution with $s\asymp ET^2$, $-c\asymp E^2T$.

Measure the largest ordered fall on the specified interval, allowing equality of the two speeds,
$$
 \Delta=\max_{E\le e\le e'\le E^{3/4}}\big[D(e)-D(e')\big].
$$
Set
$$
 a_*=2\log 2-1,\quad a_c(T)=a_*-\frac{2+a_*}{T},
 \qquad d=\frac{T}{T-1}\max\{a_c(T)-a,0\},\qquad
 \epsilon_T=T^2\exp(-T/4).
$$

**Theorem.** Uniformly over the indicated family,
$$
 0\le \Delta/E\le C(d^2/T+\epsilon_T). \tag{2}
$$
For $d\ge\exp(-T/10)$ put $\ell=\log(T/d)$ and $Q=T+3\ell+2\ell^2/T$. Then
$$
 \frac{\Delta}{E}=\frac{d^2}{2Q}\left(1+O(T^{-1})\right),\qquad
 \frac{D(E)-D(E(1+d/Q))}{E}=\frac{d^2}{2Q}\left(1+O(T^{-1})\right). \tag{3}
$$
All such beds pass the five-level test for large $T$. In particular for $a=a_*-\beta/T$ with fixed $\beta>2+a_*$ the largest fall is asymptotic to
$$
 \frac{E}{2T^3}(\beta-2-a_*)^2.
$$
For fixed $\beta\le2+a_*$ the fall in this interval is at most $O(E\epsilon_T)$.

For comparison [3, §6] obtained the limit of $T[D(E(1+z/T))-D(E)]/E$ for **fixed** $z>0$, namely $z(a-a_*+z/2)$ up to $o(1)$. In the critical example above each fixed $z$ gives a rise in the limit. It misses the drop at relative offsets of order $T^{-2}$. Even at fixed $a<a_*$ in our range, (3) resolves the $3\log T$ correction in the denominator. When $\ell/T$ stays positive the quadratic logarithm also contributes at leading order.

The shifted threshold $a_c$ is exact for the local comparison profile on our interval. For the circle we prove the bounds (2)–(3). They leave open a drop on the scale of the error and do not rule out other mechanisms elsewhere on the curve.

## 2. Uniform comparison on the larger interval

We use two inputs of Xie [3, §§1,3]. We give the details of their use because the offsets and the speed interval change. If a probability $\nu$ has residual $b-eG*\nu-\int b\,d\nu\le\varepsilon$ everywhere, then
$$
 \left|D(e)-\int b'\,d\nu\right|
 \le 2\sqrt{\|b''\|_\infty\varepsilon}. \tag{4}
$$
Indeed test this inequality at $x+t$ and the exact one at $y-t$, and integrate against $d\mu_e(x)d\nu(y)$. Oddness cancels the kernels. Taylor's estimate for both signs and optimization in $|t|$ give (4).

Write
$$
 e_0=-2c\cos\alpha/g=E\frac{aT}{T^2+1+aT},\quad
 4e_0/5\le e\le E^{3/4},\quad V=1+2\log(8/e),\quad P=eV .
$$
Throughout, $V\asymp T$, $P\le CTE^{3/4}$ and $|c|\le C e s$. Let
$$
 \begin{aligned}
 F_V(x)&=x^2[(V-2\log x)^2+1],&
 j_V(x)&=x^2(V-2\log x),\\
 R&=8(2c\cos\alpha+eg)/e^2,&
 J_V(m)&=K+j_V(m)+j_V(1-m).
 \end{aligned}
$$
Use the continuous extensions at zero. Solve
$$
 F_V(m)-F_V(1-m)=R \tag{5}
$$
with $m$ clipped to the nearer endpoint of $[0,1]$ when $R$ is outside the range (zero below, one above). This is unambiguous since $F'_V(x)=2x(V-1-2\log x)^2$.

The two-line pressure formula of [3, §3] applies to each such $V$ and $m$. At centers $x_1=\alpha,\ x_2=\pi-\alpha$ it uses quadratic beds $b(x_i)-2v^2$ in the displacement $v$, self kernel $2w(1-\log|w|)$ and cross kernel $G(x_i-x_j)+Kw$, with $w$ the difference of displacements. Put masses $(m_1,m_2)=(m,1-m)$ at displacements distributed as
$$
 -\frac e4[K+m_i(V-2\log m_i)]+\frac{em_i}{4}(t-1),
 \qquad \frac1{2\pi}\sqrt{\frac{4-t}{t}}\,dt,\quad 0<t<4 .
$$
A zero mass places no points. In this local model the payoff on a loaded interval equals the maximum on its line. The first line's maximum minus the second's is $e^2[R-F_V(m)+F_V(1-m)]/8$. These facts follow from the exact log-potential calculation of [3], which applies regardless of the size of the parameter $a$ once $V$ is large. Thus (5), including clipping, makes the local roof inequality hold everywhere on both lines, with equality on the pressure support. Its constant is the modeled mean bed by oddness. The mean quadratic-bed slope is $eJ_V(m)$ by the mean of $t$, which is one.

Push this probability to the circle. Its support lies at displacements $O(P)$, uniformly even for vanishing masses since $x\log x$ is bounded. The true payoff $b-eG*\nu$ is maximized within $O(P)$ of a center. In fact, at distance $h$ from the nearest one the bed loss is at least $h^2/2-|c|h$ for small $s$, by completing the square in $\sin x-s/4$ and using $|\sin x-s/4|\ge h/2$ (sine difference formula with $h\le\pi/2+\alpha$). The kernel modulus is bounded by $C h(1+|\log h|)$ by integration of $G'$, hence by $C Vh$ for $h\ge e$. Comparison with this center proves the localization.

For $|v|=O(P)$ the bed derivative differs from $-4v$ by
$O(P(s+P)^2+|c|(s+P))=O(P(s+P)^2)$. This follows by writing the derivative as $-4(\sin x-s/4)\cos x-c\sin x$ and expanding the two cosine factors in the first term about the center's limiting angle. The kernel derivative errors are $O((s+P)^2)$ by expanding $\log(\sin(w/2)/(w/2))$ for self interactions and $\log\cos((\pm 2\alpha+w)/2)$ for cross interactions. Integrate the errors from displacement zero, where the constants were kept exactly. The resulting payoff error, including the mean bed correction, is $O(P^2(s+P)^2)$ since $e\le P$. Localization makes this an upper bound on the global residual up to an absolute factor. By (4) and the slope estimate,
$$
 |D(e)-eJ_V(m)|\le C P(s+P)\le C T^2 E^{3/2}\le C E\epsilon_T . \tag{6}
$$
In the middle bound use $s=O(ET^2)=o(TE^{3/4})$. This estimates values, without differentiating any unknown circle pressure.

## 3. Location of the only possible large fall

On $1\le r=e/E\le E^{-1/4}$ set $U=T-2\log r$ and
$$
 H(r,u)=F_U(1-u)-F_U(u),\quad
 J(r,u)=K+j_U(1-u)+j_U(u),\quad
 R(r)=\frac{T^2+1+aT}{r}-\frac{aT}{r^2}.
$$
The minority mass $u=1-m$ satisfies $H(r,u)=R(r)$ and $u(1)=0$. For $r>1$ it lies in $(0,1/2)$. Indeed $R>0$ and the logarithmic derivative of $R/(U^2+1)$ with respect to $\log r$ is $-1+O(T^{-1})$, starting from ratio one. Write
$$
 \Phi(r)=rJ(r,u(r)).
$$
By (6), $D(Er)/E=\Phi(r)+O(\epsilon_T)$ uniformly.

First, $\Phi'>0$ on $[2,E^{-1/4}]$ for large $T$. For details let a dot denote the total derivative in $\log r$ and put $\rho=R/U^2$. Uniformly over the whole interval,
$$
 H/U^2=1-2u+O(T^{-1}),\quad
 \dot\rho=-\rho+O(T^{-1}),\quad
 \rho=O(1/r).
$$
In the first expansion the error bound persists after one $u$ derivative, and also after up to two partial derivatives in $\log r$, by boundedness of $x\log^j x$ for $j=1,2$. It follows that $1-2u=\rho+O(T^{-1})$ and $\dot u=\rho/2+O(T^{-1})$. Likewise $J=U[(1-u)^2+u^2]+O(1)$ with the error bounded through first partial derivatives. Therefore
$$
 \Phi'=J+\dot J=U(1-\rho^2)/2+O(1).
$$
Here $\rho\le 1/2+O(T^{-1})$ for $r\ge2$ by monotonicity of $R/U^2$ and its value at 2.

Next restrict to $[1,2]$. The same expansions give $u=u_0+O(T^{-1})$ in $C^1$, with $u_0=(1-1/r)/2$. Thus $u\asymp r-1$. Differentiating at one from the right,
$$
 u'(1+)=\frac{T^2-(4+a)T+1}{2(T-1)^2},\qquad
 \Phi'(1+)=T+K-2-\frac{T^2-(4+a)T+1}{T-1}
           =\frac{T}{T-1}(a-a_c(T)). \tag{7}
$$
To control the full interval we keep the singular terms in the second derivative. For $1<r\le2$,
$$
 u''=u_0''+O(T^{-1})-\frac{H_{uu}}{H_u}(u')^2.
$$
Indeed differentiate $H/U^2=\rho$ twice, leaving the pure second $u$ derivative explicit. The remaining numerator $\rho''-\partial_{rr}(H/U^2)-2u'\partial_{ru}(H/U^2)$ is $(1/r)''+O(T^{-1})$, and the denominator is $-2+O(T^{-1})$.

Since $J_{uu}=4U-12-4\log(u(1-u))$, it follows that
$$
 \Phi''=\frac{T}{r^3}+O(1)
 +r(u')^2\left[-4\log(u(1-u))-\frac{J_u}{H_u} H_{uu}\right]. \tag{8}
$$
To see the regular part, expand $2(J_r+J_u u')+r(J_{rr}+2J_{ru}u'+J_{uu}(u')^2+J_u u'')$. After setting aside the bracket in (8), replacement by $U=T$ and $u_0,u_0',u_0''$ in the order-$T$ terms costs $O(1)$. Their sum is the second derivative of $T(r+1/r)/2$.

Here $J_u\le0$ since $j_U'$ is increasing, and $H_u<0$. Moreover
$$
 H_{uu}=F_U''(1-u)-F_U''(u)\le0,\qquad
 F_U''(x)=2(U-1-2\log x)(U-5-2\log x).
$$
The bracket is nonnegative. In particular $\Phi''\ge T/9$ on $(1,2]$ eventually. It is locally integrable up to one, since the singularities are at most quadratic in $\log(r-1)$ for fixed $T$.

Thus for $d=0$ the comparison profile increases throughout. For $d>0$ there is a unique minimum at $1+h_*$, $0<h_*\le9d/T$, preceded by a decrease and followed by an increase. The maximal ordered fall of $\Phi$ is from one to this minimum and is at most $9d^2/(2T)$ by the lower curvature bound. The difference of the maximal falls of two continuous functions is at most twice their sup distance. This proves (2) for the original drag.

## 4. Resolving the critical window

For $h=r-1\in(0,20/T]$ let $y=\log(1/h)$. In (8) use
$$
 \begin{aligned}
 H_{uu}&=-8Ty-8y^2+O(T+y),\\
 J_u/H_u&=1/T+O(T^{-2}),\qquad r(u')^2=1/4+O(T^{-1}).
 \end{aligned}
$$
For the first formula use $-\log u=y+O(1)$ and the explicit $F_U''$. The second follows from $H_u=-2U^2+O(U)$, $J_u=-2U(1-2u)+O(1)$ and $u=O(1/T)$. All errors here are uniform even as $y$ becomes unbounded. Consequently
$$
 \Phi''(1+h)=T+3y+2y^2/T+O(1+y/T+y^2/T^2). \tag{9}
$$

Suppose $d\ge\exp(-T/10)$. Then $1\le Q/T\le2$ eventually. At $h=vd/Q$ for $0<v\le20$, (9) applies since $d<1$, with $y=\ell+\log(Q/T)-\log v$. Hence
$$
 |\Phi''(1+vd/Q)-Q|\le C(1+|\log v|^2).
$$
Integration once gives $\Phi'(1+vd/Q)=-d+vd+O(d/T)$ and integration twice gives
$$
 \Phi(1+vd/Q)-\Phi(1)
   =\frac{d^2}{Q}\left[-v+\frac{v^2}2+O(T^{-1})\right]
$$
uniformly up to both ends, using integrability at zero. The minimizer lies in this range by $h_*\le9d/T$. In particular $h_*=(d/Q)(1+O(T^{-1}))$ for the comparison profile. The minimum and the test at $v=1$ give the same leading fall. Since $\epsilon_T Q/d^2=O(T^3\exp(-T/20))$, the value error (6) is absorbed in (3), both for the chosen pair and for the maximum. This step makes no monotonicity assertion about the exact pressure model.

## 5. Five speeds on one bed

Use $4e_0/5,\ e_0,\ E,\ E(1+d/Q),\ 5$ in order in the regime of (3). At $e=\lambda e_0$ the right side of (5) is
$8g(\lambda-1)/(\lambda^2e_0)$. For $\lambda=4/5$ it is negative of order $T^3$, so $m=0$. At $\lambda=1$ it is zero and $m=1/2$. At both speeds $V=T+O(\log T)$, so the first drags are asymptotic to $4e_0T/5$ and $e_0T/2$, respectively, by (6) and $e_0\asymp E/T$. The third drag is asymptotic to $ET$, which exceeds both. The fourth is smaller by (3). Finally at $e=5$ the density relative to uniform measure
$$
 1+(-4\sin(2x)-c\sin x+s\cos x)/5
$$
is positive. Fourier substitution gives equality throughout the roof constraint and drag $(4+(c^2+s^2)/2)/5\ge4/5$. Since the fourth drag tends to zero this gives the last strict comparison. The five levels answer [1] and include the critical example of Section 1.

## References

1. [PC-91437](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91437), [proposal 14177](https://github.com/OpenRSI-Foundation/physics-commons/issues/14177), X. Zhang and Z. Cui, [model and background](https://github.com/DelicateNorman/glacier-drag-peaks/blob/41f35eb063c78181829f4e4591ebeb9aecc29bae/proof.md).
2. Y. Sultan Abylkairov, [14705](https://github.com/OpenRSI-Foundation/physics-commons/issues/14705), [explicit example](https://github.com/sultan11th/physics-commons-research/blob/c297087358f0dd6203af18fb7d5b1ce6649a29a3/pc-91437/proof.md).
3. [15365](https://github.com/OpenRSI-Foundation/physics-commons/issues/15365), Zequn Xie, [near-harmonic family, comparison inequality and two-line pressure](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91437/submission/proof.md).
4. [The Cryosphere 17, 4797 (2023)](https://tc.copernicus.org/articles/17/4797/2023/), physical background only. The theorem uses the precise model in [1].
