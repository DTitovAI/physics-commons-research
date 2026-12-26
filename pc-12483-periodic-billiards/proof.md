# Periodic billiards on the spacelike and timelike parts of a convex hypersurface

## 1. Result

Let $M=\partial K$ be smooth and strictly convex in $\mathbb R^{p,q}$ as in [PC-12483](https://openrsi.foundation/openrsi-physics/commons/p/PC-012483/). Count cyclic $n$-tuples modulo rotations and reversal, $n\ge3$. Repetitions of shorter orbits are allowed in this count, as in Farber and Tabachnikov [FT, p. 2]. A count of least periods is indicated separately.

**Theorem.** Use $d=p$ to count spacelike orbits and $d=q$ to count timelike orbits. In each count all impact normals can be required to have the same causal type as the edges. The following are universal lower bounds.

* For $d\ge3$ and an odd prime $n$ there are at least
$$
                    (d-2)(n-1)+2 \tag{1}
$$
orbits, all of least period $n$.
* For $d=2$ there are at least $n-1$ for odd $n$ and $n$ for even $n$, with at least $\varphi(n)$ of least period $n$ in either case.
* For $d\ge3$ and arbitrary $n$ take the largest of the following applicable bounds:
$$
\begin{array}{ll}
 d\,{\bf1}_{2\mid n}+\displaystyle\sum_{\substack{\ell\mid n\\\ell\ {\rm odd\ prime}}}
 ((d-2)(\ell-1)+2), & \text{all } n,\\
 \lfloor\log_2(n-1)\rfloor+2, & \text{all } n,\\
 n, & d\ \text{even},\\
 (n+1)/2, & d\ \text{odd and } n\ \text{odd}.
\end{array} \tag{2}
$$
* For $d=1$ the same-normal sector permits no odd cycle. For even $n$ it contains at least the repeated diameter. The odd-period case with unrestricted normals in this sign is left open.

In particular both signs have positive bounds for every period if $p,q\ge2$. The sharp minima and primitive composite counts for general $d\ge3$ are not claimed. The contribution to [T, §3] is the passage to indefinite geometry. We prove that the cyclic configuration space for an ordinary sphere **of the corresponding sign dimension** supplies a lower bound despite the singular reflection locus. No genericity, quadric hypothesis or positive lower curvature bound is required.

## 2. Two cutoffs

Work with a positive sign of dimension $d$ and negative sign of dimension $e$, switching the sign of the form and exchanging coordinates to count the other type. Write $J=\operatorname{diag}(I_d,-I_e)$, $[v,w]=v\cdot Jw$, $Q(v)=[v,v]$. Dots and $|\cdot|$ use the Euclidean metric. Translate so $r\overline B\subset K$ for some $r>0$. Denote the Euclidean outer unit normal by $N$, and set $F=N\cdot JN$. For cyclically indexed vertices on $M$ use
$$
 l_i=\sqrt{Q(x_{i+1}-x_i)},\qquad
 u_i=(x_{i+1}-x_i)/l_i,\qquad L=\sum_i l_i.
$$
Only consider positive radicands. Our compact set $X$ is given by
$$
                         l_i\ge\epsilon,\qquad F(x_i)\ge\delta \tag{3}
$$
for sufficiently small $\epsilon>0$, then sufficiently small regular $\delta>0$. The constraints have two uses. They permit transport of configurations as the body varies and admit a strict ascent direction for $L$ at every boundary point. We give the details since compactness of the table by itself would not ensure either property.

### Normal faces

At $F(x)=\delta$ let $P=I-NN^T$ and use $Z=PJN$. Then $dF(Z)=2 Z\cdot dN(Z)>0$ at a regular level. Indeed the shape operator with this convention is positive semidefinite, and equality would imply $dN(Z)=0$ and hence $dF=0$. For every neighbor $y$ with $Q(x-y)\ge\epsilon^2$ the derivative of the incident length moving $x$ along $Z$ is
$$
             \frac{N(x)\cdot(x-y)-\delta JN(x)\cdot(x-y)}{\sqrt{Q(x-y)}}>0.
$$
The first term in the numerator has a strictly positive minimum on these pairs by strict support and compactness, while the other term tends uniformly to zero. This works uniformly for a compact smooth family of strictly convex bodies.

### Chord faces and a stress estimate

Suppose nonnegative weights $\lambda_i$, not all zero, give stationarity on $M^n$ of $\sum_i\lambda_i l_i$. Put $v_i=\lambda_i u_i$. At each vertex
$$
 v_{i-1}-v_i=t_i JN_i,\qquad
 t_i F_i=N_i\cdot(v_{i-1}-v_i). \tag{4}
$$
The right hand side is strictly positive if either incident weight is positive, by strict support. Thus $t_i\ge0$, and summation by parts gives
$$
 r\sum_i |v_{i-1}-v_i|\le\sum_i t_i N_i\cdot x_i
       =\sum_i\lambda_i l_i,\qquad
 \max_i|v_i|\le \sum_i |v_{i-1}-v_i|. \tag{5}
$$
For the second inequality zero belongs to the convex hull of the $v_i$, by a zero weight or by $\sum_i(l_i/\lambda_i)v_i=0$.

If only edges with $l_i=\epsilon$ carry weights, (5) is impossible for $n\epsilon<r$, since $\lambda_i\le|v_i|$. Thus the active length differentials admit a simultaneous strictly positive direction by the finite-dimensional alternative for linear inequalities (zero is outside their convex hull). The same conclusion holds including the active normal constraints. Indeed any nonnegative dependence evaluated on $Z$ at one active normal vertex forces its normal coefficient and both incident length coefficients to vanish. This applies at every such vertex and leaves only the already excluded length dependence.

### Strict ascent through all faces

Include $dL$ among the differentials. An active normal face excludes any dependence with a positive coefficient of $dL$ by the same $Z$ test. Without an active normal face a dependence involving $dL$ can be divided by its coefficient and would give (4) with
$$
 \lambda_i=1\ \text{if }l_i>\epsilon,\qquad
 \lambda_i\ge1\ \text{if } l_i=\epsilon .
$$
Here at least one edge is active. We exclude this for all sufficiently small $\epsilon$ with $F_i>0$, without needing a uniform positive lower bound on $F_i$.

Otherwise take a sequence $\epsilon\downarrow0$ with such configurations. From (5),
$$
 (r-n\epsilon)\max_i|v_i|\le n\,\mathrm{diam}(K).
$$
Pass to convergent subsequences of points and velocities, retaining a fixed active index. Some limiting length is positive, since (5) also implies $r\le n\max l_i$. Choose a zero limiting length $l_i$ immediately after a positive limiting length $l_{i-1}$. The short chord collapses in Euclidean distance since $|u_i|\le |v_i|$ is bounded. Its bounded weighted direction has $N_i\cdot v_i\to0$, by tangency of limiting secants. On the other hand, pairing (4) with $v_{i-1}+v_i$ gives
$$
 t_i N_i\cdot(v_{i-1}+v_i)=\lambda_{i-1}^2-\lambda_i^2\le0
$$
eventually. This contradicts the strictly positive limiting $N_i\cdot v_{i-1}$ of the long incoming chord. Thus at every boundary point a tangent vector to $M^n$ strictly increases $L$ and all active constraints.

At interior critical points (4) holds with all weights one. Pairing with $u_{i-1}+u_i$ shows $N_i\cdot u_{i-1}=-N_i\cdot u_i$. The difference is normal, so this is exactly nonsingular reflection in the metric $J$. Conversely we need no assumption on the other trajectories. If $d=1$, a reflection with $F_i>0$ interchanges the two components of $Q=1$ (it reverses a positive unit normal and preserves $Q$). Hence the first-coordinate signs must alternate.

## 3. Transport from the sphere

Hereafter take $d\ge2$. Write
$$
 G=\{(a_i)\in(S^{d-1})^n:a_i\ne a_{i+1}\}.
$$
We construct $D_n$-equivariant maps $G\to X\to G$ whose composition is equivariantly homotopic to the identity on $G$.

Join the body to the Euclidean ball by taking sublevels at one of $(1-t)\rho_K^2+t|x|^2$, where $\rho_K$ is its gauge, $0\le t\le1$. These boundaries are smooth by homogeneity, away from zero, vary by a smooth radial parametrization and have positive second fundamental form for $t>0$ by convexity and the added quadratic. There is a common inball radius. Choose $\epsilon$ small enough for §2 on the given body and $n\epsilon$ below this common radius. Choose $0<\delta<1$ sufficiently small for the uniform normal-face test and regular on the given boundary by Sard. It is then regular on all intermediate boundaries, since $|PJN|^2=1-\delta^2$ and curvature there is positive.

In radial coordinates use the fixed ambient product of spheres. At any point of the family (3), the strict directions for the constraints alone from §2 can be multiplied by a large positive number to dominate the time derivatives of the active constraints, for either prescribed speed $dt/d\tau=+1$ or $-1$. They work in a neighborhood for every constraint active there, shrinking to exclude inactive ones. Patch by partitions of unity and average over $D_n$. This gives smooth time-dependent fields in a neighborhood of the compact total constrained set. Their forward flows in the specified time directions preserve the constraints by strict inward derivatives at contact. They exist across the interval by compactness. The resulting two maps between endpoint fibers are equivariant homotopy inverses. For each composition shorten the trip out and back continuously to zero duration. This does not require the fields to be mutual negatives.

For the round ball, a point of the normal cutoff has form $(R(y)a,y)$ with $|y|^2\le(1-\delta)/2$, $R(y)=\sqrt{1-|y|^2}>0$. The radius function is 1-Lipschitz on this time ball. Thus
$$
 Q((R(y)a,y)-(R(z)b,z))
 =(R(y)-R(z))^2-|y-z|^2+R(y)R(z)|a-b|^2\le |a-b|^2 .
$$
Projection to the $a_i$ lands in $G_\epsilon$, the sphere configurations with chord lengths at least $\epsilon$. It has the equatorial section $y_i=0$.

For clarity, $G$ itself can be pushed equivariantly into $G_\epsilon$ by a homotopy in $G$. Choose $2n\epsilon<1$. Wherever the minimum chord length $m$ is at most $2\epsilon$, all minimizing lengths admit a common increasing tangent direction by (4)–(5) on the Euclidean unit sphere ($J=I$, $r=1$). On the open set of distinct neighbors with $m<2\epsilon$, patch local fields making these derivatives greater than one. Locally only the previous minimizers can become minimal. Average over $D_n$ and multiply by an invariant smooth cutoff equal to one for $m\le\epsilon$ and zero for $m\ge 3\epsilon/2$. The minimum increases at speed at least one below $\epsilon$ and is nondecreasing elsewhere, by the one-sided derivative of a finite minimum. Each trajectory stays in a compact subset away from collisions. Flow for time $\epsilon$. Composing this push, the section and transport in one direction, then reverse transport, projection and inclusion, proves the assertion.

## 4. From topology to orbits

We spell out the category argument to allow intersecting faces and nonfree dihedral actions. If there are infinitely many critical orbits the numerical bounds are automatic for $n$ prime or for the count allowing repetitions. Otherwise $X$ admits a cover by at most one relatively open invariant set per critical $D_n$-orbit, each deformable equivariantly in $X$ into that finite orbit.

Indeed take an invariant smooth ascent field, by patching the simultaneous strict directions of §2 at the boundary with gradient directions inside and using the gradient near interior critical points. It strictly increases $L$ off the critical set and gives a positive-time semiflow of $X$. Around every orbit at a critical value $b$ take small disjoint unions of balls inside $X$, equivariantly contractible to the orbit using an invariant metric. Off a smaller union the derivative of $L$ is bounded below by a positive constant in a fixed compact band around $b$ containing no other critical values. A fixed short time takes the smaller union into the larger one for all intervening times by bounded speed. For sufficiently small $\gamma>0$, this time takes $\{L\ge b-\gamma\}$ into the union of the larger balls and $\{L>b+\gamma\}$: paths avoiding the smaller balls gain more than $2\gamma$ if they stay in the band. Bands without critical values are crossed in uniform finite time. Pulling back open covers by these time maps and concatenating homotopies proves the assertion by descent from above the maximum. This argument also works in any invariant union of components open and closed in $X$.

Pull this cover to $G$ using §3. Each inclusion in $G$ deforms equivariantly to a map into a finite set (use the homotopy of the composition first). In positive degree all ordinary cohomology classes therefore restrict to zero on each member. A nonzero product of $k$ positive-degree classes implies at least $k+1$ members by the relative cup product. When $d\ge3$, $G$ is path connected, e.g. by moving vertices one at a time via distinct spare points avoiding the finitely many forbidden neighbors. On taking the cyclic quotient each cover set is categorical in $G/C_n$: its inclusion deforms into a finite set, whose points can be joined to one basepoint. Thus a bound for the *cyclic* quotient counts **dihedral** orbits without a factor of two.

For prime $n\ge3$, [BHTZ, Theorem 3.2 and §3.4] gives normalized category of $G/C_n$ at least $(n-1)(d-2)+1$. Their definition uses one less than the number of open sets. This proves (1). A tuple with unequal neighbors of prime length cannot be a repetition. For (2), [FT, Corollary 6] gives mod-two cup length $\lfloor\log_2(n-1)\rfloor+1$ for sphere dimension $d-1>1$. For odd sphere dimension at least three, [F, Theorem 18] gives the nonzero rational product $u\sigma_1^{n-2}$. For even sphere dimension and odd $n$, [F, Theorem 19] gives $w\sigma_2^{(n-3)/2}$, meaning just $w$ for $n=3$. This proves the three cup bounds. The divisor bound adds repetitions of distinct least prime periods and, for even $n$, the $d$ diameters of [KT, Theorem 3.7]. A diameter in the stated sign has normal of that sign. Repetition preserves inequivalence modulo the dihedral action.

For $d=2$ use the counterclockwise increments between consecutive circle points, each in $(0,2\pi)$. Their sum is $2\pi k$ with $1\le k<n$. Each chamber is a circle times an open convex slice of the increment cube. Reversal exchanges $k$ and $n-k$. Label points of $X$ by the chamber of their image in $G$ under §3. For each $k<n/2$ the union with labels $k,n-k$ is invariant, open and closed, and contains the image of the $k$ chamber under the forward map. One critical orbit cannot suffice there. Its cover would contract the inclusion of the chamber into $G$ to a finite set, contradicting the circle factor. This argument applies separately if a union has infinitely many critical orbits. When $\gcd(k,n)=1$, any such critical tuple has least period $n$, since a repetition by a factor $j>1$ projects by equivariance to a $j$-fold repetition, forcing $j\mid k$. At even $n$, add the two repeated diameters, necessarily in the middle chamber by two-step invariance. Counting the pairs and the coprime labels gives the asserted bounds.

## 5. Context and limits

The positive-sign restriction on impact normals is a device to produce trajectories. It does not classify all trajectories. In particular with only one positive direction the alternation argument cannot exclude odd cycles using other normals. See for comparison the three-periodic ellipse examples in [Adabrah, Dragović and Radnović, §4.1](https://arxiv.org/abs/1906.04911). Neither the planar classification nor primitive composite bounds in higher sign dimension follow from the transport. The argument requires a strictly convex smooth body, with no flat segments. It uses no integrability of the billiard map.

* [T] S. Tabachnikov, [A Baker's Dozen of Problems, §3](https://doi.org/10.1007/s40598-014-0001-3).
* [KT] B. Khesin and S. Tabachnikov, [Pseudo-Riemannian geodesics and billiards](https://arxiv.org/abs/math/0608620), Theorem 3.7.
* [FT] M. Farber and S. Tabachnikov, [Topology of cyclic configuration spaces and periodic trajectories of multi-dimensional billiards](https://arxiv.org/abs/math/9911226), §3 and Corollary 6.
* [F] M. Farber, [Topology of billiard problems, II](https://arxiv.org/abs/math/0006085), Theorems 18 and 19.
* [BHTZ] P. V. M. Blagojević, M. Harrison, S. Tabachnikov and G. M. Ziegler, [Counting Periodic Trajectories of Finsler Billiards](https://arxiv.org/abs/1712.07930), Theorem 3.2. Compare [Karasev, Theorem 7](https://arxiv.org/abs/0905.1761) for the cohomological index.
