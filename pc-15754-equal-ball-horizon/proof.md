# A rational periodic equal-ball construction in every dimension

## Statement

Fix an integer $d\ge2$. In particular the construction covers every $d\ge4$ in [Physics Commons PC-15754](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15754). All distances in the covering space are Euclidean. The period lattice is $\mathbb Z^d$. Put

$$
n=16d,\quad B=n+2,\quad H=\lceil\sqrt{64d}\rceil,\quad
A=\big(128(d+1)^2 H^d\big)^2,
$$

$$
D=A(1,B,\ldots,B^{d-1})^T,\qquad R=d\sum_i D_i,\qquad M=8R^2 .
$$

Write $h(x)=\sum_{i=1}^d \operatorname{dist}(x_i,\mathbb Z)^2$.
For each $z\in\{0,\ldots,M-1\}^d$ use the following centre modulo the period lattice and the following common radius:

$$
 c_z=\frac{z-Dh(z/M)}{M},\qquad r=\frac1{4M}.
 \tag{1}
$$

This is an index formula for all $M^d$ centres, without a search or an unspecified choice. Each coordinate has denominator dividing $M^3$. The following two assertions give strict margins.

* Different lifted centres have distance at least $7/(8M)$.
* On **every closed straight segment of length one** there is a point within $11/(64M)$ of a centre.

The second distance is smaller than $r$. In particular every line crosses a ball interior, even under the convention that tangencies do not stop a free flight.

## 1. Why a small change of a grid suffices

Extend (1) to all $z\in\mathbb Z^d$. It satisfies $c_{z+Mk}=c_z+k$ for integer $k$. Each summand of $h$ is 1-Lipschitz in its coordinate since the distance lies in $[0,1/2]$. Hence $0\le h\le d/4$ and $h$ is $\sqrt d$-Lipschitz. The map $x\mapsto D h(x)$ has norm at most $R/4$ and Lipschitz constant at most $R$. Consequently

$$
 M\|c_z-c_{z'}\|\ge(1-R/M)\|z-z'\|.
$$

Here $R/M\le1/8$. This proves separation, including translated copies, and shows that the listed centres are distinct modulo one.

Consider the auxiliary map $T(x)=Mx+D h(x)$. Suppose $\|T(x)-z\|<1/8$ for an integer vector $z$. Then $\|x-z/M\|<(1/8+R/4)/M$, so

$$
 M\|x-c_z\|\le\|T(x)-z\|+\|D(h(x)-h(z/M))\|
 < \frac18+\frac{R}{M}\left(\frac18+\frac R4\right)
 \le \frac{11}{64}.
 \tag{2}
$$

Thus the explicit single correction in (1) suffices. It remains to force a near-integer value of $T$ along every segment.

## 2. A Fourier test whose positive set lies inside the target

On the unit torus take the real trigonometric polynomial

$$
 P(y)=\left(\frac1{16}-\sum_i\sin^2(\pi y_i)\right)
                \prod_i\cos^{2n}(\pi y_i).
$$

If $P(y)>0$ then $\operatorname{dist}(y,\mathbb Z^d)<1/8$, since $|\sin(\pi t)|\ge2\operatorname{dist}(t,\mathbb Z)$. Only the sign of the test matters. We record three estimates for the Fourier convention $e(t)=\exp(2\pi i t)$.

1. Its frequencies satisfy $\|k\|_\infty\le n+1=B-1$.
2. The sum of absolute Fourier coefficients is at most $d+1$. The cosine power has nonnegative Fourier coefficients summing to one. The sine square has sum of absolute coefficients one. Apply the product bound for convolution of coefficients.
3. Write $b_n=4^{-n}\binom{2n}n$, the mean of $\cos^{2n}(\pi t)$ over one period. Since $b_{n+1}/b_n=(2n+1)/(2n+2)$, the mean is

$$
 \widehat P(0)=b_n^d\left(\frac1{16}-\frac d{2n+2}\right)
 > \frac1{32H^d}.
 \tag{3}
$$

Indeed $b_n\ge1/(2\sqrt n)$ by induction from $n=1$, using $(2n+1)^2\ge4n(n+1)$, and $H\ge 2\sqrt n$.

## 3. No direction escapes the test

Take $x(t)=x_0+tv$ for $0\le t\le1$, with $\|v\|=1$. For each moving coordinate, the nearest integer changes at most once in the open time interval. A constant coordinate on a half-integer plane can use either nearest integer throughout. There are at most $d+1$ subintervals. On each, $h(x(t))$ is a quadratic with leading coefficient $\sum_i v_i^2=1$. Endpoints have no effect on integrals.

Fix a nonzero frequency in the support of $P$. Its dot product with $D$ has magnitude at least $A$. In fact if the largest power present is $B^s$, the lower powers can cancel at most $(B-1)\sum_{j<s}B^j=B^s-1$ against a leading term of magnitude at least $B^s$. Thus $k\cdot T(x(t))$ has quadratic coefficient of magnitude at least $A$ on every piece, independently of the linear part and of the direction.

For real $a\ne0,b,c$ and any interval $J$,

$$
 \left|\int_J e(at^2+bt+c)\,dt\right|\le3/\sqrt{|a|}.
$$

To see this, complete the square and scale to $e(\pm u^2)$. The part in $[-1,1]$ costs at most 2. On $[l,h]\subset[1,\infty)$, integration by parts with derivative $\pm 4\pi i u$ times the exponential bounds the integral by $(1/l+1/h+1/l-1/h)/(4\pi)\le 1/(2\pi)$. The negative side has the same bound. The argument allows stationary points and arbitrarily short pieces.

Summing the finite Fourier series now gives

$$
 \int_0^1 P(T(x(t)))\,dt
 \ \ge\ \widehat P(0)-\frac{3(d+1)^2}{\sqrt A}
 \ >\ \frac{1}{128H^d}>0.
$$

There is a time with positive test value. Applying (2) proves the second assertion. This argument is uniform in both $x_0$ and $v$. No rational-direction approximation is used.

## Scope and size

This answers the explicit-arrangement question in [Dettmann, Open problem 2](https://arxiv.org/pdf/1402.7010#page=5) under the interpretation requiring a family in every dimension. The distinction from earlier existence results and low-dimensional explicit examples is discussed in [the review](review.md). The formula is intentionally large. Its indices and integer constants use $O(d^2\log(d+1))$ bits per centre in total, since $\log M=O(d\log(d+1))$. Listing the entire cell is far more expensive. No bound on a minimal cell count or a useful packing density is claimed.
