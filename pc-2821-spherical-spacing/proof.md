# Near-best separation on the two-sphere forces local triangular order and near-minimal critical energy

## 1. Statement and relation to existing results

Use chord distances, count ordered distinct pairs, and write $a=\sqrt{2/\sqrt3}$ and $a_n=a\sqrt{4\pi/n}$. Let $X_n\subset S^2$ have $n$ points, separated by at least $a_n(1-\epsilon_n)$ with $0\le\epsilon_n\to0$. Write $E(X)=\sum_{x\ne y\in X}|x-y|^{-2}$ and $e_n=\min_{\#X=n}E(X)$.

**Theorem.**

1. At a uniformly chosen site, in tangent coordinates divided by $a_n$, the distance in local point configuration topology to the rotations of the triangular lattice of spacing one tends to zero in probability. Precisely, for each fixed window radius and tolerance, except at $o(n)$ sites one can choose a rotation so that every point in the window has a partner within tolerance in the other configuration, in both directions. Partners may cross the boundary by the tolerance. Equivalently one may use local vague convergence, or matching on disks whose boundary misses the limiting lattice. A diagonal choice gives a single fraction $1-o(1)$ of sites and rotations there with convergence on every fixed scale.
2. If $\epsilon_n\log n\to0$, then $E(X_n)-e_n=o(n^2)$.
3. This sufficient scale is sharp in order for a guarantee from separation alone. For every $b>0$ there are sets with $\epsilon_n=b/\log n$ for all sufficiently large $n$ and $\liminf (E(X_n)-e_n)/n^2>0$.

In [PC-2821](https://openrsi.foundation/openrsi-physics/commons/p/PC-002821/) the relative loss is $O(n^{-1/6})$, so both answers are affirmative. The last part tests a weaker hypothesis outside the problem.

[Steinerberger](https://arxiv.org/abs/2607.08049) constructed specific competitive configurations. [Zhang](https://hexagonmath.org/pdf/2612.00494v1) studies packing, defects and rigidity in planar limits. For the separate minimum-energy question see [Kangqiao Liu, PC-1132, #1249](https://github.com/OpenRSI-Foundation/physics-commons/issues/1249). I use the planar Gaussian inequality of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf), and develop the padded period and spherical Gaussian comparisons from my [PC-9152, #4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422) and [PC-13130, #4425](https://github.com/OpenRSI-Foundation/physics-commons/issues/4425). All arguments from those submissions needed here are included below. The main issue is controlling *every* sequence at the stated spacing, including the accumulated effect of distant pairs. We compare to arbitrary configurations directly, without needing the explicit second-order minimum coefficient.

## 2. Spherical cells and a count uniform in the cap radius

Rescale to the sphere of radius $R=\sqrt{n/(4\pi)}$ and area $n$. Write $s=a(1-\epsilon_n)$. On this sphere complete the set to a maximal $s$-separated set $Y$ by adding sites. This takes finitely many additions since chord caps of radius $s/2$ about the sites have disjoint interiors. Every point is within chord distance $s$ of a site. We work with sufficiently large $n$, so $a/2\le s\le a$. A chord cap of radius $r\le2R$ has area exactly $\pi r^2$ by the formula for cap height. For larger $r$ the cap is the full sphere.

Use the Voronoi polygons of $Y$, joining two sites in the adjacency graph if their cells share an edge. The cells are intersections of hemispheres inside caps of radius $s$. The graph is simple and planar on the sphere, also at ties between more than three cells: draw edges via interior points of shared sides. Two adjacent sites are at most $2s$ apart, and the packing of caps of radius $s/2$ bounds the degree by an absolute constant. Let $m_i\ge3$ be the number of sides of cell $i$ and $A_i$ its spherical area.

Gnomonically project a cell from the center of the sphere onto the tangent plane at its site. The result is convex, with supporting lines at distances $R\tan(\alpha/2)\ge s/2$ for angles $\alpha$ between adjacent sites as viewed from the sphere center. This follows by intersecting the perpendicular bisector plane with the tangent plane. The polygon lies within radius $2s$ for large $n$ and the ratio of spherical to planar area elements is $(1+|u|^2/R^2)^{-3/2}=1+O(n^{-1})$. Consequently
$$
 A_i\ge s^2\phi(m_i)-C/n,\qquad \phi(m)=\tfrac m4\tan(\pi/m). \tag{1}
$$
Indeed move the supporting lines inward to touch the centered disk of radius $s/2$. The successive angles between normals are in $(0,\pi)$ since the polygon is bounded with the origin interior. For the resulting tangential polygon the area is $(s/2)^2$ times the sum of the tangents of half these angles. Jensen's inequality proves (1). In the planar inequality equality requires the centered regular polygon with this inradius. The function $\phi$ is strictly decreasing and strictly convex on $[3,\infty)$ by differentiation, and $a^2\phi(6)=1$.

Write $m=\#Y$. Summing the supporting-line bound at six, using $\sum_i m_i\le6m$, gives
$$
 n\ge m\big((1-\epsilon_n)^2-C/n\big),\qquad
 m-n=O(n\epsilon_n+1). \tag{2}
$$
For a cap of radius $r\le2R$ let $I$ be the sites of $Y$ therein. The sum of their degrees is at most six times the number of sites in the cap enlarged by $2s$ in chord radius. The number added by enlargement is $O(r+1)$ by packing disjoint small caps into a chord annulus with radii clipped to $[0,2R]$. Thus $\sum_{i\in I}(m_i-6)\le C(r+1)$. Their cells fit inside the cap enlarged by $s$, increasing area by at most $C(r+1)$. Summing (1) on $I$ gives for any center $x$ and all $r\ge0$
$$
 \#(X_n^{\rm sc}\cap B(x,r))
 \le (1+C(\epsilon_n+1/n))\min(\pi r^2,n)+C(r+1), \tag{3}
$$
where the superscript denotes scaling to radius $R$. For $r\ge2R$ the result is immediate. The coefficient one of the area term is essential.

## 3. Local rigidity

By (1) and (2), the nonnegative quantities
$$
 A_i+C/n-s^2\big[\phi(6)+\phi'(6)(m_i-6)\big]
$$
have sum $O(n\epsilon_n+1)$. Indeed the degree correction in the sum is nonpositive. By strict convexity and the bounded degrees, all but $o(n)$ sites have six sides and area tending uniformly to one. To see this discard defects exceeding $\sqrt{\epsilon_n+1/n}$. Their projected polygons approach centered regular hexagons of inradius $a/2$, up to rotation. If this failed, take a convergent subsequence of the bounded polygons using their at most six vertices. The limit contains the disk of radius $a/2$, has area one and at most six sides. The planar inequality behind (1), including its strict equality condition, forces exactly that hexagon. In particular no side disappears, and the supporting normals and offsets converge after cyclic indexing.

Discard the added sites as well. For every fixed distance $D$, only $o(n)$ original sites are within $D$ of any added or exceptional site. This follows from (2) and a uniform $O_D(1)$ bound on the number of sites in such a ball. By letting $D$ increase sufficiently slowly, obtain a fraction tending to one with good neighborhoods of radii tending to infinity.

For clarity, any rooted local limit along such neighborhoods is triangular. In exponential coordinates at the root on the scaled sphere the metrics and chord distances tend to Euclidean ones on fixed bounded sets. Separation and the local count bound give subsequential compactness by diagonal extraction on expanding disks. Each limiting point has six neighbors at distance $a$ at angles spaced by $\pi/3$: the edges just obtained are bisectors and $R\tan(\alpha/2)\to a/2$ for their adjacent sites. The normal directions are the directions to those sites. This reasoning is valid in the root chart too, as transitions between bounded tangent charts tend to rigid motions. A seventh neighbor at that distance is impossible by separation. The edge back to a previously reached site fixes the six directions at the next one. Induction fills a triangular lattice through the origin. Its covering radius $a/\sqrt3<a$ forbids any additional site. This proves the first claim by compactness, using rotations chosen from one adjacent edge at each good root and dividing by $a$. In particular the same conclusion holds for orthogonal tangent projection restricted to the near patch.

## 4. A planar bound with arbitrary occupancy

Let $\Lambda$ be the triangular lattice of covolume one. For $t>0$ put
$$
 \theta(t)=\sum_{v\in\Lambda}e^{-t|v|^2},\qquad
 f_t(d)=d\,\theta(t/d)\quad(d>0),\qquad f_t(0)=0 .
$$
This is continuous and convex in $d\ge0$ since $d e^{-b/d}$ is convex for $b\ge0$, and the series is locally uniformly convergent at finite positive densities with a continuous extension at zero.

For any $k$ points $u_i$ in a planar square of side $L\ge1$ write $H=\sum_{i,j}e^{-t|u_i-u_j|^2}$, including the diagonal. Put $B=L+\sqrt L$. Then
$$
 (1+\eta_t(L))H\ \ge\ B^2 f_t(k/B^2),\qquad
 0\le\eta_t(L)\le C_t L^2e^{-tL}\quad(L\ge1). \tag{P}
$$
To see this, repeat the square at periods $B$ in both directions. The all-image sum per period, including the diagonal, is at least $k\theta(tB^2/k)$ by the planar Gaussian inequality of [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/Universal-optimality-of-the-triangular-lattice-September-23-2026/paper.pdf). Indeed rescale the periodic configuration to unit density. For each fixed pattern the Gaussian energy per site in expanding disks equals its period average, by first truncating the distance, removing a boundary strip of vanishing area fraction, and then using the uniformly summable tails over translates of that period. For coincident points approximate by distinct points in the square and use continuity of the sums. The case $k=0$ is immediate.

For image indices with maximum norm $j\ge1$, all pair distances are at least $jB-L\ge j\sqrt L$, and there are $8j$ such indices. Their total contribution is at most $C_t k^2 e^{-tL}$. Partition into at most $4L^2$ unit or smaller squares. Counting ordered pairs within the same small square gives $H\ge e^{-2t} k^2/(4L^2)$. This absorbs the image error as in (P), uniformly even for unbounded occupancies.

## 5. The lower comparison without any separation

For any $n$ points on the radius-$R$ sphere define
$$
 P_n(t)=\frac1n\sum_{i\ne j}e^{-t|x_i-x_j|^2},\qquad
 J_n(t)=\int_{S_R^2}e^{-t|x-y|^2}\,dA(y)=\frac\pi t(1-e^{-4R^2t}).
$$
Here $dA$ is ordinary surface area and the last equality uses the exact chord cap area. For every fixed $t>0$,
$$
 \liminf_n (1+P_n(t))\ge\theta(t). \tag{4}
$$
Choose a uniformly rotated orthonormal frame with base point on the sphere. Let $Q$ be the exponential image of a centered side-$L$ square in this frame with $L$ fixed, $n$ sufficiently large. Its area $A_n$ tends to $L^2$ from below by the spherical area factor $\sin(r/R)/(r/R)$. Every point is included with probability $A_n/n$. The expected occupancy is $A_n$. Chord distances of images do not exceed distances in the square, by the radial and angular factors of the exponential map. Thus the expected in-window planar sum $H$ is at most $A_n(1+P_n(t))$, by bounding joint inclusion by inclusion of the first point. By (P) and Jensen,
$$
 (1+\eta_t(L))A_n(1+P_n(t))\ge B^2 f_t(A_n/B^2).
$$
Let $n$ tend to infinity and then $L$ to infinity, proving (4).

Use the reference
$$
 b_n(t)=\theta(t)-1-(\pi/t)e^{-4R^2t},
 \qquad B_n=\int_0^\infty b_n(t)\,dt .
$$
Poisson summation gives $\theta(t)-\pi/t=(\pi/t)\sum_{q\in\Lambda^*\setminus\{0\}}\exp(-\pi^2|q|^2/t)$ with dual defined by integer pairings. Hence $b_n$ is bounded near zero for fixed $n$ and integrable at infinity. Positive definiteness of the Gaussian in ambient three-space, applied to the difference of counting and surface measures of equal mass, yields $1+P_n\ge J_n$. Thus
$$
 P_n-b_n\ge-(\theta(t)-\pi/t)\quad(0<t\le1),\qquad
 P_n-b_n\ge-(\theta(t)-1)\quad(t\ge1). \tag{5}
$$
These are integrable lower envelopes by Poisson summation and the Gaussian lattice tail. Since $\int_0^\infty P_n(t)\,dt=4\pi E(X_n)/n^2$ after undoing the scaling, Fatou and (4) give
$$
 \liminf_n\big(4\pi e_n/n^2-B_n\big)\ge0 . \tag{6}
$$
Here one can apply the argument to a minimizing sequence for each $n$. The use of (4) does not exclude close pairs in those minimizers.

## 6. Upper comparison for every separated sequence

Under the separation hypothesis, (3) gives polynomial growth of local counts. Therefore the local limit of §3 gives $P_n(t)\to\theta(t)-1$ at each fixed $t>0$: truncate the Gaussian to a continuous compactly supported test, average over sites using the uniform count and the vanishing exceptional fraction, then send the cutoff to infinity. For $t\ge1$ the positive separation and annular summation bound $P_n(t)\le Ce^{-ct}$ uniformly for large $n$. Convergence of $\int_h^\infty(P_n-b_n)$ to zero follows for each $h>0$ by dominated convergence.

At small $t$, integrate (3) against $2tr e^{-tr^2}dr$ on $[0,\infty)$ and average the centers over all sites. The result is
$$
 1+P_n(t)\le (1+C(\epsilon_n+1/n))J_n(t)+C(1+t^{-1/2}).
$$
In particular, since $\theta(t)\ge\pi/t$,
$$
 \int_0^h(P_n-b_n)\,dt\le
 C(\epsilon_n+1/n)(1+\log n)+C(h+\sqrt h),\quad 0<h\le1, \tag{7}
$$
using $J_n(t)\le\min(n,\pi/t)$. Send $n$ to infinity, then $h$ to zero. Equations (6) and (7) prove the second claim without evaluating $B_n$.

## 7. Sharpness of the logarithmic condition

We include the existence argument for the well-separated comparison sets. On the radius-$R$ sphere radially project the six faces of the cube $[-1,1]^3$, subdividing each face into $k^2$ equal squares with $k=\lceil n^{1/6}\rceil$. Flatten each patch by using the differential of its radial map at its center on the parameter square. This gives a parallelogram. On every face the unscaled map $x\mapsto x/|x|$ has bounded second derivatives and its differential on the face has singular values bounded above and away from zero. The mean value estimate on differences thus compares chord distances within the patch to planar distances up to factors $1+O(1/k)$, uniformly; areas have the same relative accuracy. Parallelograms have total area $n(1+O(1/k))$ and total perimeter $O(kR)$.

Remove a strip of fixed width $10a$ at each edge. This costs $O(kR)$ area. In each remainder use a translate of the triangular lattice of spacing $a(1-D/k)$ with at least the mean number of sites, equal to the remaining area divided by $(1-D/k)^2$ by translation averaging. For fixed sufficiently large $D$ the combined count is at least $n$, since $kR/n=O(1/k)$. Sites from different patches are separated too: a shortest surface path must meet an edge of the starting patch, at chord distance at least $5a$, and any chord on the sphere is at least $2/\pi$ times its shortest arc. Keep any $n$ sites. This proves existence with relative loss $O(n^{-1/6})$ for every large $n$. In particular (6) and §6 give $4\pi e_n/n^2=B_n+o(1)$.

Fix $b>0$, $q=\lfloor bn/\log n\rfloor$ and $m=n+q$. Take such a comparison set of $m$ points on the unit sphere. A random cap of area fraction $q/(2m)$ contains on average $q/2$ sites. Choose one containing at most $q$, remove all its sites, then delete arbitrarily until $n$ remain. Relative to $a_n$ the spacing ratio is at least $\sqrt{n/m}(1-O(m^{-1/6}))\ge1-b/\log n$ for large $n$. Rescale this set to radius $R$ as before. The empty cap has chord radius $2R\sqrt{q/(2m)}$. Its concentric half-chord-radius cap has area fraction $f=q/(8m)$ and chord distance at least $d=R\sqrt{q/(2m)}$ from each remaining site.

Apply Cauchy-Schwarz for the positive Gaussian kernel to the counting measure and the area measure restricted to the complement of the smaller cap. The latter has squared kernel norm at most $(1-f)nJ_n$, and the cross term is at least $n(J_n-(\pi/t)e^{-td^2})$ by integrating the chord tail. Uniformly for $n^{-1/2}\le t\le1$ the relative loss in that cross term is $o(f)$ since $d^2$ has order $n/\log n$. Consequently for sufficiently large $n$
$$
 1+P_n(t)\ge(1+f/2)J_n(t)
 \quad(n^{-1/2}\le t\le1).
$$
Apply the Fatou argument of §5 to $P_n-b_n$ with $(f/2)J_n$ subtracted on this interval. It has the same lower envelopes (5) and the same pointwise lower limit bound, since $f\to0$. The integral of the subtracted term tends to $\pi b/32$ by the formula for $J_n$. Therefore
$$
 \liminf_n \frac{E(X_n)-e_n}{n^2}\ge b/128>0 .
$$
These examples still have the local order in part 1. No optimality of the coefficient $1/128$ is asserted.
