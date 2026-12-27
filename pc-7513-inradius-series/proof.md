# PC-7513 · Effective two-sided approximation of the sharp inradius constant

**Partial result.** Effective two-sided approximation of the sharp constant for $d\ge 2$, $1<p<q\le\infty$ and $s=1-d/p+d/q>0$, with a truncation bound uniform over bounded open convex domains of arbitrary eccentricity.

For the infimum $I(d,p,q)$, exhaustive finite maximizations yield $u_n^{-p}\le I\le l_n^{-p}$ with explicit width bound $F(d,p,q)2^{-ns}$ in (3). Translation and piecewise affine recovery give uniform control. This is a partial result. No numerical value, improved numerical bound, usable characterization of the sharp constant or extremal shape is obtained for any triple. The scheme is not computationally practical. Already for $(d,p,q)=(2,2,4)$ the first grid has $76801^{1089}-1$ nonzero arrays before the hull test, about $10^{5320}$, and (3) first beats the elementary interval width at $n=32$.

## 1. Two-sided approximations and their cost

Use $d\ge2$, $1<p<q\le\infty$, $a=1/p-1/q$, $s=1-da>0$, with $1/\infty=0$. This covers exactly the requested range. We give a series for [PC-7513](https://openrsi.foundation/openrsi-physics/commons/p/PC-007513/) involving only finite integer tables and real powers at each order. The geometric truncation estimate is uniform over **all** bounded convex domains, even with no bound on their diameter divided by their inradius. The size of the tables is very large.

For $n=1,2,\ldots$ put
$$
 L=2^n,\qquad \delta=1/L,\qquad h=\delta^2,\qquad
 \eta=h^2/(2L+6)^d,\qquad W=d+1.
$$
Use integer arrays $m=(m_j)_{j\in\mathbb Z^d}$, zero outside $|hj|_\infty\le L+2$, with
$$
 0\le m_j\le W h^{-d}/\eta.
$$
Omit the zero array. Keep an array precisely when the convex hull of its occupied sites $hj$ has inradius at most $1+\sqrt d(\delta+h)$. Lower-dimensional hulls have inradius zero. This test only uses algebraic numbers. For a full-dimensional hull, list supporting facet inequalities $v\cdot x\le b$ by enumerating affinely independent $d$-tuples and testing the remaining points. Maximize $r\ge0$ subject to $v\cdot x+r|v|\le b$ by intersecting sets of $d+1$ independent bounding planes in $(x,r)$ and testing feasibility. The polytope is compact.

Write $b_j=\eta m_j$. For a permutation $\pi$ of the coordinates let $t_0=0$, $t_k=\sum_{i=1}^k e_{\pi(i)}$. Define
$$
 E(b)^p=\frac{h^d}{d!}\sum_{j,\pi}
 \left(\sum_{k=1}^d\left|\frac{b_{j+t_k}-b_{j+t_{k-1}}}{h}\right|^2\right)^{p/2},
 \qquad B(b)=\left(h^d\sum_j b_j^q\right)^{1/q}.
$$
For infinite $q$ use $\max_j b_j$. Include every cube incident to any occupied site, also at the edge of the table. Let $T_n$ be the largest $B(b)/E(b)$ in this finite list. A single occupied site is allowed and every nonzero table has $E>0$. A finite maximum can equally be written by folding $(x+y+|x-y|)/2$.

Here are the coefficients for the series. Put
$$
 c=2^{-d-1},\quad C=\sqrt d/s+W,\quad
 D=\sqrt d\,(d!)^a,\quad H=\sqrt d/s+2d+1,
 \quad A=2dW,\quad G=d^2+2d .
$$
Define the running bounds starting at $l_0=c,\ u_0=C$ by
$$
\begin{split}
 l_n&=\max\left(l_{n-1},\frac{T_n-Dh^s}{(1+\sqrt d(\delta+2h))^s}\right),\\
 u_n&=\min\left(u_{n-1},(1+A\delta)
            \big((1+G\delta)T_n+H\delta^s\big)\right).
\end{split} \tag{1}
$$
The upper bounds on the embedding norm give the following telescoping identity for the infimum.
$$
 \boxed{\displaystyle I(d,p,q)=C^{-p}+\sum_{n\ge1}(u_n^{-p}-u_{n-1}^{-p}).} \tag{2}
$$
At order $n\ge1$, its value lies in $[u_n^{-p},l_n^{-p}]$. An a priori bound for the width is
$$
 p c^{-p-1} 2^{-ns}
 \left[(A+G+AG+3\sqrt d)((1+3\sqrt d)C+D)+(1+A)H+D\right]. \tag{3}
$$
There is no domain, PDE or variational oracle in (1)–(3). For computable real inputs within the range, powers and finite maxima may be evaluated to arbitrary absolute precision without deciding ties. An outward rounding allowance may be added to (3). The series simply rewrites the limit of the running bounds.

**Cost.** For $(d,p,q)=(2,2,4)$ and $n=1$, $L=2$, $h=1/4$ and $\eta=1/1600$. Each coordinate of a site index ranges from $-16$ to $16$, giving $33^2=1089$ sites. Each entry has $3\cdot16\cdot1600+1=76801$ choices. Excluding the zero array gives the count above before testing the hull. For these parameters $s=1/2$, $c=1/8$ and $C=3+2\sqrt2$. The factor $F$ multiplying $2^{-n/2}$ in (3) is between $4075300$ and $4075500$. The width $c^{-2}-C^{-2}$ lies between $63$ and $64$. At $n=31$ the a priori width bound exceeds $87$ and at $n=32$ it is below $63$. Thus $32$ is the first order at which this particular estimate improves on the initial width. The actual widths could be smaller. This is a cost check, with no evaluation of $T_n$.

## 2. Bounds and localization

Let $K$ be the supremum of $\|u\|_q/\|\nabla u\|_p$ over the specified test functions and open bounded convex sets of inradius one. By dilation the bound for radius $R$ is $K R^s$, and $I=K^{-p}$. We may also test compactly supported Lipschitz functions inside an open set, by mollification in $W^{1,p}$ and uniformly. Take absolute values and extend by zero throughout.

Every such unit-inradius domain lies in a slab of width at most $W$. Translate an incenter to zero. Among unit support normals with support value one, zero is in their convex hull. Otherwise shift the ball center slightly away from all these normals, increasing the minimum support distance by compactness and strict separation. By Carathéodory take a convex combination of at most $d+1$ such normals giving zero. One weight is at least $1/(d+1)$, so in the corresponding direction the upper support is one and the opposite support at most $d$, by summing the other inequalities. Integrating on lines across this slab gives
$\|u\|_p\le W\|\nabla u\|_p$ by the fundamental theorem of calculus and Hölder.

Let $J_\rho$ mean averaging over the centered cube of half-side $\rho$. The basic smoothing estimate is
$$
 \|u-J_\rho u\|_q\le (\sqrt d/s)\rho^s\|\nabla u\|_p. \tag{4}
$$
Indeed integration on radial segments bounds the absolute difference by $\sqrt d\,\rho\int_0^1 J_{t\rho}|\nabla u|\,dt$. Each average maps $L^p$ to $L^q$ with norm at most $(2t\rho)^{-da}$ by the $L^p$ and supremum bounds. The integral of $t^{-da}$ is $1/s$. This proves (4), including $q=\infty$. At $\rho=1$ this and the slab bound give $K\le C$. The tent $(1-|x|_\infty)_+$ on the unit cube has gradient norm at most $2^{d/p}$ and is at least $1/2$ on a cube of volume one. Use slightly enlarged cubes and let the enlargement tend to zero to get $K\ge c$.

For $\chi(x)=\prod_i(1-|x_i|/L)_+$ we have
$\|\nabla\chi\|_p/\|\chi\|_p\le d(p+1)^{1/p}/L\le2d/L$.
Let $\chi_z(x)=\chi(x-z)$. Then
$$
 \int\|\chi_z u\|_q^p\,dz\ge\|\chi\|_p^p\|u\|_q^p,\qquad
 \left(\int\|\nabla(\chi_z u)\|_p^p\,dz\right)^{1/p}
 \le (1+A/L)\|\chi\|_p\|\nabla u\|_p.
$$
The first follows by concavity of the $p/q$ power under the probability density $|u|^q/\|u\|_q^q$, or by evaluation at a maximum point for $q=\infty$. The second is the triangle inequality in $(x,z)$ and the slab bound. Consequently the supremum of localized ratios is at least the original ratio divided by $1+A/L$. Translate each nonzero localized function to support in $[-L,L]^d$ and normalize its gradient norm to one. It remains supported in a translate of the original domain. No assumption is made on the location of its inball.

## 3. From a localized function to the integer list

For such a function $f$ put $v=J_\delta f$ and let $b_j^*$ be the average of $v$ on $Q_j=hj+[0,h)^d$. Identify an array with the step function on these cubes when taking norms. We have
$$
 \|v-b^*\|_p\le dh,\qquad \|v-b^*\|_\infty\le \sqrt d\,h(2\delta)^{-d/p}.
$$
For the first, subtract successive coordinate averages on the grid using the one-dimensional estimate on length $h$ and contraction. For the second use $\|\nabla v\|_\infty\le(2\delta)^{-d/p}$ and cube diameter. Interpolation gives $\|v-b^*\|_q\le 2d h\delta^{-da}$. Round down each entry to a multiple of $\eta$ to get $b$. The support restriction on sites follows from the two averaging steps and $\delta+h\le 2$. Each occupied site is within $\sqrt d(\delta+h)$ of the initial translated convex body. Convex hulls preserve the inclusion in the body plus this ball. For a closed convex body addition of a radius-$r$ ball raises inradius by exactly $r$, by adding $r$ to every unit support value and maximizing the minimum support distance over centers. The hull test therefore passes. Also $b_j^*\le W h^{-d/p}$. The step-function error of rounding in either $L^p$ or $L^q$ is at most $h^2$, since the involved cubes have total volume at most $(2L+6)^d$. Thus (4) yields
$$
 \|f\|_q\le B(b)+H\delta^s. \tag{5}
$$

For a fixed $\pi$, view the $d$ edge differences divided by $h$ in $E$ as vector components in their actual coordinate directions. For the unrounded array on cube $Q_j$, component $\pi(k)$ is the cube average of
$$
 \int_0^1 \partial_{\pi(k)}v(x+h t_{k-1}+\theta h e_{\pi(k)})\,d\theta .
$$
With the translation omitted the common averaged gradient has vector $L^p$ norm at most one. Each translated component differs in $L^p$ from that version by at most $dh/\delta$. Indeed the $L^1$ change of the normalized averaging kernel under these shifts is at most the sum of the absolute coordinate shifts divided by $\delta$, by telescoping coordinates. Apply convolution to $\partial_{\pi(k)} f$ and average. Summing the component errors gives $d^2 h/\delta$. Rounding adds at most $2dh^2/h$ by translations of the grid error. Taking the normalized $p$-mean over permutations yields
$$
 E(b)\le1+G\delta. \tag{6}
$$
Since $B(b)\le T_n E(b)$ even for the zero array, localization and (5)–(6) prove the upper bound on $K$ in (1).

## 4. From any table back to an admissible test

Interpolate affinely on the simplices in each grid cube with vertices $h(j+t_k)$ for $k=0,\ldots,d$. These simplices correspond to the orderings of the fractional coordinates, with consistent traces on common faces. The resulting continuous compactly supported function $g$ has $\|\nabla g\|_p=E(b)$ by the constant gradients and simplex volume $h^d/d!$. Its support lies within $\sqrt d h$ of the hull of occupied sites. Enlarge that hull by an open ball of radius $\sqrt d h+\tau$, apply the scaled inequality and let $\tau\downarrow0$. This works also for a flat hull.
$$
 \|g\|_q\le K (1+\sqrt d(\delta+2h))^s E(b).
$$
On each simplex the step function equals its base vertex value a.e., hence the error is bounded by $\sqrt d h$ times the gradient magnitude there. The $\ell^q$ norm of these magnitudes is at most their $\ell^p$ norm, giving
$\|b-g\|_q\le D h^s E(b)$ with the same proof for the maximum. This gives the lower bound on $K$ in (1).

Finally $T_n\le(1+3\sqrt d)C+D$. Subtract the two untrimmed bounds in (1), use $1-(1+x)^{-s}\le x$, $h^s,\delta\le\delta^s$ and this last bound. Applying the derivative bound for $x^{-p}$ on $[c,\infty)$ gives (3). This proves (2) with both directions of sharpness.

## Context

[Brasco, Open problem 1 following Proposition 6.3](https://arxiv.org/abs/1808.09684) asks for the sharp number in this inequality. [Colbrook, AIM 1016](https://raw.githubusercontent.com/MColbrook/AIM/main/research/solutions/1016-inradius-critical-asymptotics/aim1016.pdf) gives a large-$q$ asymptotic in the critical case and a bound in a supremum-norm regime. The additional result here is a uniform two-sided error estimate for the finite approximation at each fixed admissible triple. The localization and uniform recovery estimates are essential. Listing more and more trial shapes alone would only give one side.
