# The three- and four-puncture constants with direction-dependent length

Denis Titov · PC-11779

## 1. Statement

Under the hypotheses and conventions of [PC-11779](https://openrsi.foundation/openrsi-physics/commons/p/PC-011779/) and [Jabbour and Sabourau (JS), Definition 2.1 and Theorem 1.3](https://ems.press/content/serial-article-files/39032), the two suprema are
$$
c_3=\sqrt{2\pi},\qquad c_4=\sqrt{\pi}.
$$
Here $A$ denotes finite Holmes–Thompson area. The first problem concerns geodesics with a single crossing and one end in each face. The second counts **all** noncontractible closed geodesics, including peripheral ones. The class allows reversible metrics. Both length bounds are strict for each surface. We give smooth complete sequences approaching the constants, without claiming uniqueness of the limits.

For three ends we use exactly the upper bound of JS, Theorem 1.3(1). Our contribution in this case is the matching construction and the check of its descent. For four ends we improve $2\sqrt{\pi/3}$ and give a direct check of sharpness, which also follows from [JS, Theorem 1.2(2)](https://ems.press/content/serial-article-files/39032).

## 2. Four ends force a symmetric stable norm

On $\mathbb R^2/\mathbb Z^2$ let $J=-I$. It has the four half-lattice classes as fixed points. Its quotient is a sphere ($0=2\chi-4$ by the branched covering formula). As in [JS, §4 and §5](https://ems.press/content/serial-article-files/39032), identify the punctured quotient with the given four-ended sphere. The lifted metric has area $2A$.

Here are details ensuring that the cap construction retains the isometry even for directed lengths. Choose an oriented loop of length $M$ essential on the filled torus. About each puncture choose a small round disk missing this loop, disjoint from the other disks. Choose a smaller concentric circle in each disk. For forward completeness put this circle outside the forward closed $M$-neighborhood of the outer boundary, compact by the Hopf–Rinow property for complete locally compact Finsler length spaces. For backward completeness use the analogous backward neighborhood. One may do this downstairs and lift, since projection preserves path lengths and a finite cover is proper. Thus the outgoing traversal toward the puncture in the first case, or the return traversal in the second, costs more than $M$. This applies in particular to bi-complete metrics. These are the usual completeness conventions for the question. As in the remote-end step in JS, that single costly traversal suffices even if a path visits a cap several times, by using the first entry or the last exit.

For a direct justification of that compactness step even without strict convexity, suppose there were paths of uniformly bounded length from a compact set to points escaping all compact sets. Parametrize at unit speed and then stand still until a common time. Take nested compact smooth domains exhausting the surface, each inside the next and the first containing the start set in its interior. For each domain stop at the first boundary hit. The stopped paths are uniformly Lipschitz in an auxiliary metric by norm comparison on that domain. A diagonal subsequence gives convergent hit times and points on each boundary. The directed distance between successive limiting hits, and more generally from hit $i$ to hit $j>i$, is at most the difference of the limiting times by continuity of the distance. These hits form a forward Cauchy sequence escaping every compact set, a contradiction. Reverse the norm for the backward case.

Within each small circle interpolate by a radial smooth cutoff to a tiny constant Euclidean norm on the inner disk. This preserves $J$, since the two metrics being interpolated have that isometry. On a fixed compact collar the norms are bounded above by a common Euclidean multiple. The interpolating annulus can be made arbitrarily thin, and the remaining cap area arbitrarily small by scaling. Each cap costs less area than the positive area it replaces. The resulting closed torus has a possibly asymmetric metric $G$ with area $A_G<2A$ and oriented systole $s\le M$. Any essential closed loop meeting a modified region has to leave the corresponding outer disk and cross the collar in both directions. Thus a systolic geodesic stays in the unchanged region. It projects to a geodesic of the original surface. A contraction there would lift to a contraction in the punctured cover, impossible even on the filled torus. This is the degree-two reduction in JS, including their Remark 5.4.

For the stable norm $\sigma$ of $G$,
$$
\sigma(z)=\lim_{n\to\infty}d_{\widetilde G}(0,nz)/n
=\lim_{n\to\infty}d_{\widetilde G}(0,-nz)/n=\sigma(-z)
$$
on the lattice, hence everywhere. The equality applies the isometry to **both endpoints**, with no reversal of the path. By [Balacheff and Gil Moreno de Mora, Proposition 1, Theorems 10 and 8](https://ems.press/content/serial-article-files/48631) respectively, passing to the stable norm preserves the systole, does not increase Holmes–Thompson area, and on a reversible flat torus the latter area is at least $2s^2/\pi$. Therefore
$$
\frac{2}{\pi}s^2\le A_{HT}(T,\sigma)\le A_G<2A.
$$
This proves $c_4\le\sqrt{\pi}$.

## 3. The triangular co-disc and the deck transformation

For a planar convex body $K$ with zero in its interior, used as **unit co-disc**, the norm is $F_0(v)=\max_{p\in K}p(v)$. On the standard lattice torus its Holmes–Thompson area is $|K|/\pi$. For three ends use
$$
K=\operatorname{conv}\{(1,0),(0,1),(-1,-1)\},\qquad
F_0(x,y)=\max(x,y,-x-y).
$$
The area of $K$ is $3/2$. On nonzero integer vectors the maximum is a positive integer, and at $(1,0)$ it is one. The small triangle actually gives an asymmetric norm, since $F_0(1,1)=1$ and $F_0(-1,-1)=2$. The integral map
$$
R(x,y)=(y,-x-y)
$$
cyclically permutes the three readings. It has $R^3=I$, determinant one and $\det(I-R)=3$. There are three fixed classes $(I-R)^{-1}\mathbb Z^2/\mathbb Z^2$, and the quotient is a sphere by $0=3\chi-3\cdot2$. The same rotation occurs at each fixed point in an invariant Euclidean structure. Equivalently $e_1,Re_1$ are an integral basis, in which $R$ cycles the three vectors $e_1,Re_1,-e_1-Re_1$. This is a cyclic three-fold cover of the required type.

This computation addresses the descent issue in [JS, Remark 5.5](https://ems.press/content/serial-article-files/39032). The coordinate triangle in the **tangent** plane would have polar vertices $(1,1),(-2,1),(1,-2)$ of area $9/2$, the wrong area in these coordinates. In the dual plane the small triangle has exactly the area required in the flat polar inequality of [Balacheff and Gil Moreno de Mora, §3.4](https://ems.press/content/serial-article-files/48631). The displayed invariant norm, lattice and covering verify descent directly. Sharpness below relies on those computations independently of any characterization of equality in the flat inequality.

For four ends take $J=-I$ and
$$
F_0(x,y)=\max(|x|,|y|),\qquad
K=\operatorname{conv}\{\pm(1,0),\pm(0,1)\}.
$$
Its lattice minimum is one and $|K|=2$.

## 4. Complete approximations

Choose an auxiliary Euclidean structure invariant under the relevant finite linear group, by averaging inner products. Use the ordinary Euclidean structure whenever it already works. Approximate $F_0$ uniformly on the auxiliary unit circle by smooth strongly convex translation-invariant norms $F_j\ge F_0$ with the same symmetries. One explicit procedure is angular convolution with a positive smooth approximate identity, followed by averaging over the finite group and adding $(\delta_j+1/j)|v|$, where $\delta_j$ is the uniform error of the average on that circle. Convolution here averages rotated norms. Convexity and positive homogeneity persist. The Euclidean summand makes the Hessian of the norm strictly positive transverse to the radial direction, hence the squared norm has positive definite Hessian off zero. Reversibility is preserved when present. Uniform convergence implies convergence of the co-disc areas by the support function description.

Around each fixed class take a disjoint auxiliary round disk of radius $\rho_j\to0$ and delete its center. Use the same radial multiplier on every disk. Writing $\rho=\rho_j$, $r$ for the distance from its center and $u=\log(\rho/r)$, put
$$
\chi(u)=\int_0^u\eta(v)\,dv,\qquad
a(r)=\frac{\exp(\chi(u))}{1+\chi(u)} ,
$$
where $\eta$ is a smooth function between zero and one, zero on $(-\infty,0]$ and one on $[1,\infty)$. Use $a(r)F_j$ in the disks and $F_j$ outside. Then $a=1$ for $r\ge\rho$, $a\ge1$ and
$$
1+\frac{ra'(r)}{a(r)}=1-\frac{\chi(u)\eta(u)}{1+\chi(u)}>0 .
$$
As $u\to\infty$, $\chi(u)=u-c$ for a fixed $0\le c\le1$. Thus
$$
\int_0^\rho a(r)\,dr=\infty,\qquad
\int_0^\rho a(r)^2 r\,dr=O(\rho^2).
$$
Indeed after the change of variable the respective tails are proportional to $\rho/(1+u-c)$ and $\rho^2/(1+u-c)^2$. Norm equivalence gives infinite distance to the deleted points in both directions. The Holmes–Thompson density is multiplied by $a^2$, so the area change is $O(\rho^2)$ uniformly as the norms converge. The action remains isometric and free on the punctured torus. The quotient metric is smooth off the zero section, strongly convex and complete, and its area tends to the flat torus area divided by the covering degree.

## 5. Lower bound for the three-puncture figure-eight

Use the plane with all lifts of the fixed points removed. It covers the punctured sphere with group generated by lattice translations and $R$. A positively oriented small meridian of an end acts by
$$
x\longmapsto Ux+(I-U)p,
$$
where $p$ is some lift of its fixed class and $U$ is the same choice of $R$ or $R^{-1}$ for all ends. This follows by lifting in the local rotation disk. Changing the path to the meridian conjugates the transformation, which replaces the center by a lift of that same class. A negative meridian uses $U^{-1}$.

Cut a figure-eight at its double point into the two simple lobes. With the third face as exterior, the two lobes bound different once-punctured disks and have opposite orientations, since the curve goes straight through the crossing on each passage. Thus they are based meridians of different ends with opposite signs. Composing the two rotations, in one choice of order, gives
$$
x\longmapsto x+(I-U)(p-q).
$$
The vector is in the lattice since both centers represent fixed points. It is nonzero since their classes are distinct and $I-U$ is invertible. This argument works for either orientation of traversal. The integral of the lifted norm dominates $F_0$ of the total displacement by convexity and $aF_j\ge F_0$. The translation therefore costs at least one. In particular the bound survives all excursions into the ends.

Here the quotient area tends to $(3/2)/(3\pi)=1/(2\pi)$. Together with the JS upper bound this proves the first assertion.

## 6. Four punctures, including peripheral geodesics

In this construction use the ordinary Euclidean auxiliary norm and take $\rho<1/8$. The plane has centers $\tfrac12\mathbb Z^2$. A lifted period of a unit speed closed geodesic has endpoints and velocities related by an isometry
$$
g(x)=\varepsilon x+z,\qquad \varepsilon\in\{1,-1\},\quad z\in\mathbb Z^2 .
$$
All lengths upstairs dominate flat sup-norm displacement.

If the path avoids the disks it is straight by strict convexity of the smoothed norm. The terminal velocity forces $\varepsilon=1$, and the nonconstant straight segment then has nonzero integer displacement. Its length is at least one.

Otherwise start the period in a disk with center $c$. The final disk has center $g(c)$. The difference $g(c)-c$ is **integral**, since $2c$ is integral. If the centers differ, the length is at least $1-2\rho$. If they coincide and a second disk is visited along the path, the centers are at sup-norm distance at least $1/2$. The outward and return trips together cost at least $1-4\rho$.

In the remaining case $g(c)=c$ and the path sees only the one radial modification. Extend its multiplier by one outside its disk. For the arclength Lagrangian $H(x,v)=a(|x-c|)F_j(v)$, put $p=\partial_v H$. Euler–Lagrange and homogeneity give along the path
$$
\frac{d}{dt}\big[p\cdot(x-c)\big]
=\partial_x H\cdot(x-c)+p\cdot\dot x
=\left(1+\frac{ra'}{a}\right)H>0 .
$$
But the scalar has the same values at both endpoints, since $g$ fixes $c$ and acts on position relative to $c$ and on velocity by the same sign. This excludes even a one-end closed geodesic of this type. The argument is specific to geodesics. Small peripheral **curves** can be arbitrarily short.

All nonconstant closed geodesics therefore have length at least $1-4\rho$. The quotient areas tend to $2/(2\pi)=1/\pi$. This proves the second assertion and excludes approach to the earlier bound $2\sqrt{\pi/3}$.
