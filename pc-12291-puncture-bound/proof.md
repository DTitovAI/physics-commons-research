# Chromatic zeros of complete leaf-joined trees: an additive 1/10 bound

## Result

Let $G_n^r$ be the height $n$ complete $r$-ary tree with its leaves identified, $r\ge2$, $n\ge1$. For a chromatic zero $q$ write $w=q-1$ and $R=|w|$.

**Theorem.** Every such zero satisfies
$$
R<r+1/10,\qquad R\ne r. \tag{1}
$$
For any zero with $R>r$ the following stronger, height-dependent bounds hold, without any machine calculation:
$$
\begin{split}
n\log(R/r)\log(7+4\sqrt3)&\le \pi^2 &&(r=2),\\
(n+1)\log(R/r)\,r\log(r^{r-1}-1-1/r)&\le\pi^2 &&(r\ge3).
\end{split} \tag{2}
$$
In particular, a possible excess $R-r$ is $O(1/n)$ for fixed $r$, and $O(1/(nr\log r))$ as $r$ grows, uniformly in height. The proof of the uniform numerical constant in (1) also uses a finite integer calculation. It proves **strict** $R<r$ for all 270 parameter pairs in Section 5.

Royle and Sokal [1, Conjecture B.12] ask for $R<r$ without exceptions. Their Theorem 1.4 gives $R<r/\log 2$ for these graphs: they are series-parallel, and every pair has at least one endpoint of degree at most $r+1$, even with parallel edges. Their Theorem B.1 gives accumulation at every point of the radius-$r$ circle, and their discussion at B.12 reports numerical checks for $r=2$ through height 12. We use their dynamical result **Corollary B.5(a)**. The extra ingredients are a unit argument at equality, a quantitative bound from two different punctures after one or two further iterates, and a rigorous finite winding test. We do not settle the remaining thin open annulus.

## 1. Terminal polynomials

Fix the two terminal colours. Write $A_j$ for the count with equal colours, $B_j$ with prescribed distinct colours. Counting the allowed colour of each child independently and then using polynomial continuation gives
$$
A_1=0,\quad B_1=1,\qquad
A_{j+1}=(w B_j)^r,\qquad B_{j+1}=(A_j+(w-1)B_j)^r.
$$
The parallel edges in the first step just forbid equality. The full polynomial is $(w+1)(A_n+wB_n)$. For $w\ne0$ the pair cannot vanish simultaneously, by induction backwards. Each $B_j(0)$ is $1$ or $-1$, and $w^r$ divides $A_j$ for all $j$. After division of the full polynomial by $(w+1)w$ the remaining integer polynomial is monic (as is the chromatic polynomial) and has constant coefficient $\pm1$. Its roots are algebraic units. So are their complex conjugates. If $R=r$, their product would be $r^2$, impossible since the only rational integer units in the ring of algebraic integers are $\pm1$. The removed factors are harmless. This proves the boundary assertion.

Put $\lambda=-r/w$. The ratio $y_j=A_j/B_j$ obeys
$$
y_1=0,\qquad y_{j+1}=\left(1-\frac{\lambda}{r}(y_j-1)\right)^{-r}. \tag{3}
$$
For $R>r$ it is the orbit starting at $\infty$ in [1, (B.11)–(B.12)]. By [1, Corollary B.5(a)] it converges to 1 without hitting 1. A return to $\infty$ or to 0 after the initial occurrences would give a periodic orbit, impossible. Thus each $y_j$, $j\ge2$, is holomorphic with values in $\mathbb C\setminus\{0,1\}$ for $0<|\lambda|<1$. Equation (3) also gives
$$
y_j=1-\lambda^{j-1}+O(\lambda^j)\quad(j\ge2)
$$
at zero, by induction. The root condition away from $q=0,1$ is $y_n=-w$. Avoiding the pole $1-w$ alone would be insufficient.

## 2. Estimate for two punctures

Let $D^*=\{0<|z|<1\}$ and $X=\widehat{\mathbb C}\setminus\{0,1,\infty\}$. Suppose $f,g:D^*\to X$ are holomorphic and extend to zero as sphere-valued maps taking **different** puncture values, with positive local degrees $m,l$. If $f(a)=g(b)$, then
$$
ml\log(1/|a|)\log(1/|b|)\le\pi^2. \tag{4}
$$

Here are details, using the standard uniformization theorem and Schwarz–Pick. The universal cover of $X$ is the upper half-plane (the sphere is excluded by noncompactness, the plane by Little Picard). Equip the half-plane with metric $|dz|/\operatorname{Im} z$. Two based peripheral loops around different punctures give nontrivial deck transformations $P,Q$. Choose paths to the punctures as induced by the two maps, so the respective images of positive generators based at $a,b$ are $P^m,Q^l$. This follows by taking each generator down to a small circle and back. Their underlying peripheral classes are linearly independent in the first homology of $X$, as any two of the three oriented puncture classes form a basis.

These transformations are parabolic. Indeed, a once-around small loop in a punctured coordinate disk about a puncture has hyperbolic length in $X$ tending to zero, by Schwarz–Pick and the metric of the punctured disk obtained from $z\mapsto e^{2\pi i z}$. Thus the deck transformation has translation length zero, and cannot be elliptic because the action is free. They have different fixed points, since two parabolics fixing the same point in a discrete group are translations in a common coordinate and generate a cyclic group, contradicting the homology assertion.

Conjugate the fixed points to $\infty,0$ respectively. Write
$$
P=\begin{pmatrix}1&u\\0&1\end{pmatrix},\qquad Q=\begin{pmatrix}1&0\\v&1\end{pmatrix}
$$
with nonzero real $u,v$. One of $PQ^{\pm1}$ has trace $2-|uv|$. It is nonidentity, so freeness excludes $0<|uv|<4$. Let $\zeta$ be a **common lift** of the meeting point, with $Y=\operatorname{Im}\zeta$. For the lifts of the two maps choose the base lifts to hit this same point. In the punctured-disk cover, a generator moves a point of height $\log(1/|a|)/(2\pi)$ horizontally by one. The formula
$2\sinh(d(z,z')/2)=|z-z'|/\sqrt{\operatorname{Im}z\,\operatorname{Im}z'}$
and Schwarz–Pick give
$$
\frac{m|u|}{Y}\le\frac{2\pi}{\log(1/|a|)},\qquad
\frac{l|v|\,|\zeta|^2}{Y}\le\frac{2\pi}{\log(1/|b|)}.
$$
The second follows also by inversion $z\mapsto-1/z$. Since $|\zeta|^2\ge Y^2$ and $|uv|\ge4$, multiplication proves (4). In particular, one need not assume that the common lift lies on the geodesic joining the cusp points.

## 3. Taking the orbit beyond the target

Assume $R>r$ at a zero. Then $n\ge2$ and
$$
y_{n+1}=(-w)^r,\qquad
y_{n+2}=\left(\frac{w}{w-1+(-w)^r}\right)^r. \tag{5}
$$

For $r\ge3$ put $V_r=r^{r-1}-1-1/r>1$. The reverse triangle inequality yields
$|y_{n+2}|\le(R^{r-1}-1-1/R)^{-r}\le V_r^{-r}$.
Apply (4) to $f=y_{n+2}$ and $g(z)=z$ on $D^*$, with $a=\lambda,b=y_{n+2}(\lambda)$. Their punctures are 1 and 0, their degrees $n+1$ and 1. This gives the second line of (2).

For $r=2$, take $f=y_{n+1}$ and $g(z)=(1+z)^2/(4z)$ on $D^*$. The latter omits $0,1,\infty$ there and has a simple pole at zero. To solve $g(b)=y_{n+1}$ put $t=1/y_{n+1}$ and $b=t/(1+\sqrt{1-t})^2$, with the positive-real-part square root. Since $|t|\le1/4$, $\operatorname{Re}\sqrt{1-t}\ge\sqrt{3}/2$. Hence
$$
0<|b|\le(2+\sqrt3)^{-2}=(7+4\sqrt3)^{-1}.
$$
The two degrees are $n,1$, giving the first line of (2). The asymptotic statements follow by exponentiating (2).

## 4. Reduction to finitely many checks

If $R\ge r+1/10$, then $\log(R/r)\ge1/(10r+1)$. Use $\pi^2<10$, $e<11/4$ and $\log(7+4\sqrt3)>5/2$ (square and use $(11/4)^5<(7+4\sqrt3)^2$). For $r=2$ this forces $n<84$.

For $r\ge3$ we have $\log V_r>2(r-2)$. At $3$ use $23/3>(11/4)^2$. The ratio $V_4/V_3$ exceeds $(11/4)^2$. For $r\ge4$,
$$
V_{r+1}/V_r>(r+1)(1+1/r)^{r-1}\ge(r+1)(2-1/r)>(11/4)^2,
$$
where subtracting the smaller positive correction from the larger main term increases the ratio. Consequently $(n+1)(r-2)<5(10r+1)/r<52$. Since $n\ge2$, this leaves $3\le r\le19$ and it suffices to test through $\lceil52/(r-2)\rceil$.

## 5. Integer winding certificate

Run **python3 -I -B check.py** with assertions enabled, from this directory. The only library operation used for enclosures is integer square root. The script proves strict $R<r$ for $r=2$ through $n=84$, and for $3\le r\le19$ through the heights in Section 4. See checks.txt for the number of arcs and winding range per branching factor.

On the multiplier disk consider $H_j=1-\lambda y_j/r$. Its zeros are exactly the target hits there, with $H_j(0)=1$. It has no poles in the open disk by Section 1. The code encloses the images on the entire boundary, including the denominators of (3). All final image disks exclude zero. Hence every function is holomorphic on a neighborhood of the closed disk and the argument principle applies.

* A triple $(a,b,c)$ denotes the closed disk of center $(a+ib)/S$ and radius $c/S$, $S=2^{80}$. In products the radius before rounding is the sum of the two center-modulus times opposite-radius terms and the product of radii. The function normup bounds the scaled modulus from above. For inversion set $h=a^2+b^2-c^2>0$. The exact scaled center is $(a-ib)S^2/h$ and the scaled radius $cS^2/h$, by completing a square. Each coordinate is rounded down. Adding three to a floored radius covers its lost fraction and center displacement of at most $\sqrt2$ in scaled units. Repeated squaring uses only disk products.
* Use $\lambda=\pm(1+it)/(1-it)$ with $-1\le t\le1$, first plus then minus, positively oriented. At midpoint $p/d$ and half-width $1/d$ the exact center for $\lambda/r$ is given by the rational expression in cover. The derivative in $t$ has modulus at most $2/r$. The center rounding and radius follow the same rule. Failed enclosures are bisected in parameter order, with no skipped intervals. The finite run terminates without reaching the assertion limit.
* For each height, successive disks overlap at the true joint endpoint, including the last and first. Replace each true arc inside its convex disk by the broken line through the center. Each consecutive pair of centers can then be joined directly inside the union of their disks, since the center segment is covered and the union is star-shaped about their joint endpoint. These homotopies avoid zero. The code checks overlap and counts signed crossings of the positive real ray for the center polygon, using half-open vertical tests and an integer determinant. The counterclockwise square tests the sign convention. All counts are zero.

This excludes the entire exterior for the finite list and completes (1) by Section 4. The proof of (2) does not depend on this finite calculation.

## Reference

[1] G. F. Royle and A. D. Sokal, [Linear bound in terms of maxmaxflow for the chromatic roots of series-parallel graphs](https://arxiv.org/abs/1307.1721), Theorem 1.4 and Appendix B, particularly (B.11), Corollary B.5, Theorem B.1 and Conjecture B.12. [Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012291/).
