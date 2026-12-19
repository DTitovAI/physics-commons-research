# An array with controlled worst-case sensitivity

Use the setup of [the theorem](proof.md). Recall $H=L^2/N\gg\log L$, $L/N\to0$. We construct one array for each $L,N$, before choosing the unit real sky $f$. We use the real ring identity and the reflection idea of Zhang and Cui, Sections 6–9 of the [proposal note](https://github.com/DelicateNorman/pulsar-sky-resolution/blob/b896d2f40fc52c9ab23a1d42e47820fc35c2bd0b/proof.md). The new test uses a disk coordinate with a common positive radial weight and inversion parity. Angular aliasing within one parity is allowed.

## 1. Available measurements

In the coordinates of [the cap proof](cap.md), take a ring of $M$ equatorial directions with coordinates $c^M=1$. For $2\le j\le M-2$ one has
$$
 C_j=\frac1M\sum_{c^M=1} c^{-j} F_c
     =\frac{(1-r^4)\bar z^{j-2}}{2(1-\bar z^M)},\qquad r=|z|.
$$
Indeed the equatorial numerator becomes $c^2+cz-z^2-z^3/c$ over $2(1+r^2)(1-c\bar z)$. Expanding by a finite geometric sum selects powers $j-2$ through $j+1$. In a double transform with weights $c^{-j}b^k/M^2$ the **real** kernel gives
$$
 B_{jk}=(C_j\overline{C_k}+\overline{C_{M-j}}C_{M-k})/2.
$$
One may temporarily include diagonals $K_{cc}=|F_c|^2$. In $B_{jk}-2B_{j+1,k+1}+B_{j+2,k+2}$ all diagonal coefficients are zero. Substitution with $j=2+i,\ k=2+l$ gives the average under reflection $z\mapsto1/\bar z$ of
$$
 W(z)\bar z^i z^l,\qquad W(z)=\frac{(1-r^4)^2(1-r^2)^2}{4|1-\bar z^M|^2}.
$$
Thus for $g$ the even part of $f$ across this ring plane and any polynomial of separate degrees at most $M-6$,
$$
 \left|\int g W P\,d\sigma\right|
 \le4\|P\|_{\mathrm{coeff},1}\max_{c\ne b}|A_{cb} f|. \tag{R1}
$$
The coefficient norm sums absolute monomial coefficients. Reflection preserves area. Only ordered copies of measured off-diagonal pairs enter this inequality.

For $r=e^{-t}$, $z=e^{-t+i\theta}$ the sky direction is $(\operatorname{sech}t\cos\theta,\operatorname{sech}t\sin\theta,\tanh t)$ and $d\sigma=\frac12\operatorname{sech}^2t\,dt\,d\theta/(2\pi)$. Almost everywhere $W\le1$ for $t\ge0$ by $|1-\bar z^M|\ge1-r^M$. Also $W(1/\bar z)=r^{2M-12}W(z)$.

## 2. A nearby visible component

Take the constants
$$
 a=17/10,\qquad \mu=1+a/2=37/20,\qquad x_0=41/50 .
$$
Let $M$ be the least even integer at least $\mu L+10$ and $J=\lfloor N/(2M)\rfloor$. Use $J$ meridian planes spaced by $\pi/J$ modulo $\pi$, each accompanied by a second plane shifted by $\delta=1/(10L)$. Give each plane its own equatorial grid of $M$ points, rotating the grid within the plane to avoid shared directions. Fill unused slots arbitrarily with distinct points.

Let $B=\|f\|_\infty$, so $1\le B\le L+1$ by the spherical addition identity. At a maximizer fix the latitude and choose the nearest first plane as longitude zero. Then $|x|\le\pi/(2J)$ for the maximizing longitude. At a pole the even part already attains $B$. Otherwise translate $x$ toward zero by repeated pairs of reflections in the two planes, stopping within $\delta$ of zero. This uses at most $L$ translations eventually as $J\to\infty$. All reflected points are within spherical distance $\pi/(2J)+5\delta$ of the plane being used. If both even parts there are bounded by $E$, one translation changes the value by at most $4E$. At zero the bound is $E$, and moving by $\delta$ costs at most $B/10$ by the trigonometric Bernstein inequality along the latitude circle. Hence $E\ge1/(6L)$ for large $L$.

Use coordinates adapted to the ring thus found. By reflection, there is a point $(t_0,\theta_0)$ with
$$
 0\le t_0\le(\pi\mu+o(1))L/N,\qquad |g(t_0,\theta_0)|\ge1/(6L).
$$
Indeed $t$ equals spherical latitude to first order at zero. Split $g$ into its two parities under $\theta\mapsto\theta+\pi$. For one of them, denoted by $G$, the modulus at this point is at least $1/(12L)$. Write $G=\sum_{m}G_m(t)e^{im\theta}$ over $|m|\le L$ of this parity. Since $M$ is even, $W$ is invariant under the half-turn. For every $P$ of the chosen parity we therefore have $\int gWP=\int GWP$. No angular orthogonality within that parity will be required.

## 3. Polynomial with a common weight

Choose a positive even integer $s\sim x_0 N/(\pi\mu L)$, write $h=L/s\sim(\pi\mu/x_0)H$, and put $n=\lfloor ah\rfloor$. Use
$$
 y=\frac{1-r^s}{1+r^s}=\tanh(st/2).
$$
For each mode let $Q_m$ be the Taylor polynomial through order $n$ at zero of
$$
 D_m(y)=G_m\left(s^{-1}\log\frac{1+y}{1-y}\right).
$$
This function is analytic throughout $|y|<1$ and bounded there by
$$
 B_L=\exp((\pi/2+o(1))h).
$$
Indeed the fraction maps the disk to the right half-plane, hence $|\Im t|<\pi/(2s)$. The complex latitude $\phi(t)$ obtained by integrating $\operatorname{sech}t$ from zero satisfies $|\Im\phi|\le\pi\sec(\pi/(2s))/(2s)$ by a vertical segment from the real axis. On each meridian $G$ is a trigonometric polynomial in latitude of degree at most $L$, with real supremum at most $L+1$. Bounding its individual Fourier coefficients gives the claimed bound uniformly in the real longitude and hence on its longitude coefficients, since $\log L=o(h)$. This also proves analyticity by integrating the finite expansion in latitude. Cauchy's inequality, letting the radius increase to one, bounds all Taylor coefficients by $B_L$. For real $|y|<1$ the error is at most $B_L |y|^{n+1}/(1-|y|)$.

Let $l=L$ or $L+1$ have the selected parity. Define
$$
 P=r^l\left(\frac{1+r^s}2\right)^n\sum_m Q_m(y)e^{im\theta},\qquad
 V=r^l\left(\frac{1+r^s}2\right)^n .
$$
Each $r^le^{im\theta}=z^{(l+m)/2}\bar z^{(l-m)/2}$ is polynomial. The factor multiplying the $j$th Taylor coefficient besides this monomial is $2^{-n}(1+r^s)^{n-j}(1-r^s)^j$. Its coefficient norm is at most one and its separate degrees at most $sn/2$. Thus
$$
 \deg_z P,\deg_{\bar z}P\le (l+L+sn)/2\le M-6,\qquad
 \|P\|_{\mathrm{coeff},1}\le (2L+1)(n+1)B_L . \tag{R2}
$$

## 4. Error and positive signal

Set $x=s|t|$. On both hemispheres
$$
 WV\le e^{-h x}\left(\frac{1+e^{-x}}2\right)^n .
$$
For $t<0$ use inversion and $2M-12-l-sn\ge L$. Multiplication by $|y|^n$ now replaces the plus sign on the right by a minus sign. Also $(1-|y|)^{-1}\le e^x$. Hence, using $\|G\|_\infty\le L+1$,
$$
 \left|\int GWP\,d\sigma-\int G^2 WV\,d\sigma\right|
 \le (L+1)(2L+1) B_L
 \sup_{x\ge0} e^{-(h-1)x}\left(\frac{1-e^{-x}}{2}\right)^n
 =\exp\{(\pi/2-C+o(1))h\}
$$
as an upper bound, with
$$
 C=\log(1+a)+a\log(2+2/a).
$$
Indeed the maximum occurs at $e^{-x}=(h-1)/(h-1+n)$. This uniform estimate includes arbitrarily distant tails.

Put $b_L=L^{-4}$. On $t_0+b_L\le t\le t_0+2b_L$, $|\theta-\theta_0|\le b_L$, the modulus of $G$ is at least $1/(24L)$ eventually by the real meridian and longitude derivative bounds $L(L+1)$. There $W\ge b_L^4/16$ from the numerator and $|1-\bar z^M|\le2$. The area is bounded below by a constant times $b_L^2$. Since $0\le st\le x_0+o(1)$ there, we get
$$
 \int G^2 WV\,d\sigma\ge\exp\{-(D+o(1))h\},\qquad
 D=x_0+a\log\frac{2}{1+e^{-x_0}} .
$$
Now $C-\pi/2-D>.009$ and $(\pi\mu/x_0)(D+\pi/2)<20.91$. The [checks](check.py) bound both margins by rational arithmetic. Thus the error is negligible relative to the positive signal. In particular the real kernel's reflected term has not cancelled our test. Applying (R1),(R2) yields a pair response at least $\exp(-(D+\pi/2+o(1))h)$. The array RMS is at least that maximum divided by $N$, a polynomial cost. This proves the asserted upper bound on the attenuation exponent.
