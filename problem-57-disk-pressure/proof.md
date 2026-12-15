# Pressure and mesoscopic positional order of continuum hard disks

Denis Titov · Independent researcher · Physics Commons Problem 57

## 1. Statements

Use centre exclusion distance one, tangency allowed, Lebesgue activity $z=e^u$, and write
$a=\sqrt3/2$, $\rho_*=1/a$. For a square of side $L$ with arbitrary admissible exterior $\xi$, use
$$
 Z_L^\xi(z)=\sum_{n\ge0}\frac{z^n}{n!}\int_{\Lambda_L^n}
 {\bf1}_{\text{admissible relative to }\xi}\,dx_1\cdots dx_n.
$$
All constants below are absolute. Neither periodicity of the samples nor any lattice labelling is assumed. Periodization is a counting device.

**Theorem 1.** Uniformly for $u\ge 10$, $L\ge 10$,
$$
 \left|\log Z_L^\xi(e^u)-\rho_*L^2(u-2\log u)\right|
 \le C (L^2+uL). \tag{1}
$$
In particular the dimensionless pressure satisfies
$p(z)=\rho_*(\log z-2\log\log z)+O(1)$.
For some $0<c<C$ and $L\ge C u$, the particle number $N$ obeys
$$
 \mathbb P_L^\xi\left\{c/u\le \rho_*-N/L^2\le C/u\right\}
 \ge 1-2\exp(-c L^2). \tag{2}
$$
Thus any stationary infinite-volume Gibbs law has a density gap of order $1/\log z$. The [separate entropy argument](pressure.md) sharpens this to an exact leading coefficient. The present note proves the order bounds independently.

**Theorem 2.** Let $\mu$ be any stationary hard-disk DLR law at this activity. There is a bounded local sixth-harmonic bond observable $Q(x)$ with $|Q|\le1$ such that
$$
  \mathbb E_\mu[1-|Q(0)|^2]\le C/u,\qquad
  \mathbb E_\mu |Q(h)-Q(0)|\le C|h|/u. \tag{3}
$$
In particular the real two-point function is at least $1-C(1+|h|)/u$. These statements also apply to every hard-disk Gibbs state by the translation-invariance theorem of Richthammer [1]. The argument below only uses stationarity and the DLR identity. Reference [1] forbids tangencies. Conditional on a locally finite exterior, either an inserted pair or an inserted point and an exterior point being exactly at contact is a Lebesgue null event (countably many circles or their product-space counterparts). By exhaustion, a DLR law here almost surely has no tangencies, and resampling hence gives the same law under either convention.

**Theorem 3.** For $R\ge 1$, $0<t< t_0$, with probability at least
$1-C R^2/(u t)$ there are a single Euclidean motion of the unit triangular lattice and a one-to-one pairing of some of its sites with some disk centres. Every lattice site and every centre in the observation ball $B_R$ participates. Pair endpoints just outside the ball are allowed. The sum of **squared** displacements of all pairs is at most $C t^2$. In particular for $R=o(\sqrt{\log z})$ one can take $t\to0$ while this probability tends to one. The motion may depend on the sample.

These are partial results. The intervals of distances in Theorems 2 and 3 grow with activity. They do not imply nonuniqueness at any single finite activity.

## 2. A packing deficit that pays for two coordinates

Ignore the exterior for an upper bound and place the square centrally on a flat square torus of side $L+2$, area $A$. Its periodic lift is a unit-separated packing. For $N>0$ use the ordinary convex Voronoi polygons in the lift, including translates of the same point as competitors. Take one representative for each centre. Let $P_i$ have area $A_i$, $k_i$ sides of positive length and successive outward-normal gaps $\alpha_j$ in $(0,\pi)$. The gaps sum to $2\pi$. On the torus $\sum_i k_i\le6N$ by Euler and vertex degree at least three. One may count edge incidences with multiplicity or first use a large integral multiple of the period so every face embeds. Cocircularities only increase vertex degrees.

Move every support line inward to distance $1/2$ from its centre. The resulting tangent polygon lies in $P_i$ and has area $\sum_j h(\alpha_j)$ where $h(x)=\tan(x/2)/4$. Convexity gives
$$
 A_i\ge\sum_j h(\alpha_j)\ge f(k_i),\qquad
 f(s)=s\tan(\pi/s)/4,\qquad f(6)=a.
$$
Here $f'<0$ and $f''(s)=\pi^2\sec^2(\pi/s)\tan(\pi/s)/(2s^3)>0$ for $s\ge3$. Consequently
$$
 e_i=A_i-a-f'(6)(k_i-6)\ge0,\qquad
 \sum_i e_i\le D=A-aN. \tag{4}
$$
This special choice of the linear term avoids charging a typical hexagon for a nearby cell of different degree.

Call a cell good if $e_i<\epsilon=10^{-5}$.

* It has six sides. Indeed $f''\ge27/(2\cdot7^4)$ on $[5,7]$, so even the integer neighbours of six cost more than $\epsilon$ above the tangent there. Convexity handles the rest.
* Each gap differs from $\pi/3$ by less than $1/20$. For six sides $e_i$ dominates the sum of the tangent errors of $h$ at $\pi/3$. As $h''(x)\ge x/16$, a departure of $1/20$ in either direction already costs at least $(19/20)(1/20)^2/32>\epsilon$.
* If $s$ is one of the six support distances, the rectangle with normal coordinate between $1/2$ and $1/2+\min(s-1/2,1/20)$ and transverse coordinate in $[-1/10,1/10]$ lies in the polygon. All other normals make angles at least $19/20$ with this one and have projection at most $3/5$ on it, by the cosine Taylor bound. Hence their support tests give at most $(11/20)(3/5)+1/10<1/2$. The rectangle is outside the tangent polygon up to its edge. Its area costs at most $e_i$, so the corresponding neighbour distance $r_j=2s$ satisfies
$$
  1\le r_j\le 1+10e_i. \tag{5}
$$
In particular the polygon lies in the ball of radius $0.61$, by dividing the largest support distance by $\cos(0.55)$.
* Moving two consecutive neighbours radially onto the unit circle leaves their separation at least $1-20e_i$. The derivative of $2\sin(x/2)$ on the above gap range exceeds $4/5$. Hence every gap is at least $\pi/3-25e_i$ and, by summation, at most $\pi/3+125e_i$.
* Take consecutive normals bracketing the negative first coordinate direction, taking either pair in a tie. Both neighbours lie at least $0.4$ to the left of the centre, and the sine of the angle between the two distance gradients is at least $1/2$. Indeed the largest gap is less than $1.1$ and the smallest exceeds $0.95$. Their distances are less than two, so the padding excludes images from other copies of the original square.

## 3. Counting with a directed sweep

Divide the square into bins of side $1/16$ (clip the last row and column). One point at most occupies each bin. Order bins from left to right by column, and then by row. Record empty, occupied bad, or occupied good with the offsets of the preceding pair from Section 2. These are strictly earlier columns, and each offset coordinate has magnitude at most 20. The number of such records is bounded by $\exp(C L^2)$, including records which occur with probability zero. Ties can always be broken by the bin order. For fixed occupied bins the labelling multiplicity cancels $1/N!$.

Set $\theta=(u-2\log u)/a\ge c_0 u$. By (4),
$$
  e^{uN-\theta A}\le \prod_i u^2 e^{-\theta e_i}.
$$
The empty configuration contributes at most one after this normalization. Replace each bad exponential factor by $e^{-\theta\epsilon}$. For a good site retain only the two distance constraints $r_1,r_2\ge1$, the sine constraint and the bound
$$
 e^{-\theta e_i}\le
 \exp[-\theta(r_1+r_2-2)/20].
$$
These replacements hold on configurations realizing the record. Now enlarge the integration set by dropping everything except the retained tests and individual bin memberships. In reverse order the two predecessors are fixed when a good variable is integrated. Its two-distance map has absolute Jacobian at least $1/2$ on the retained set and multiplicity at most two, since two circles of distinct centres have at most two intersections. The two open half-planes of the line of centres also give this change of variables directly. Thus the unscaled integral for that variable is bounded by $4(20/\theta)^2$. The corresponding bad integral is at most $e^{-\theta\epsilon}/256$. Both bounds absorb the factor $u^2$ at a constant cost per occupied bin. This gives $\log Z_L^\xi\le\theta A+C L^2$.

For the lower bound translate a triangular lattice of spacing $1+4/u$ to have at least
$(L-4)^2/[a(1+4/u)^2]$ sites in the concentric square of side $L-4$. Averaging a translation over a fundamental domain suffices. Place one centre anywhere in a ball of radius $1/u$ at each such site, with no others. This works for every exterior. Each site contributes $\pi e^u/u^2$ after cancelling labellings. Expansion of these two inequalities gives (1).

For completeness the free pressure has a limit at fixed activity. Tiling by squares of any fixed side $b$ and dropping cross-interactions bounds the limsup by $b^{-2}\log Z_b^{\rm free}$, since the remaining strip has ideal-gas log partition at most $z$ times its area. Take the infimum in $b$, which is bounded above by the liminf. The free square of side $L-4$ fits inside any boundary condition, giving the same limit for arbitrary exteriors.

## 4. Activity tilting

For the lower tail of $N$ apply Markov to $e^{-uN/2}$, comparing $Z(e^{u/2})$ and $Z(e^u)$ with the same exterior. For $u\ge20$ the log probability of $N/L^2\le\rho_*-M/u$ is at most
$$
 (2\rho_*\log 2-M/2+C_1)L^2+C_1uL.
$$
For the upper tail, use $e^{(b-1)uN}$, $b>1$ fixed. The log probability of $N/L^2\ge\rho_*-m/u$ is at most
$$
 (-2\rho_*\log b+(b-1)m+C_1)L^2+C_1 b u L.
$$
Here $C_1$ is independent of $b$. Choose $M$ large, then $b$ sufficiently large, then $m$ small, then $L/u$ sufficiently large. For $10\le u<20$ the lower-tail event is empty after increasing $M$. This proves (2). The DLR identity averages the same estimates over exteriors. Since $N\le A/a$, taking expectations and sending $L$ to infinity gives the stated stationary density bounds.

## 5. Local observables and passage to a Gibbs law

On a good polygon define $Q$ to be the mean of $\exp(6\mathrm i\phi)$ over its six outward-normal angles $\phi$, and set $b=e_i$. On bad polygons set $Q=0,\ b=1$. Use the bad convention on an empty torus and, for definiteness, on polygon boundaries. All field integrals ignore boundaries. On a general configuration these functions are local. Look for a nearest centre within distance one, with ties giving the bad convention. Form its polygon using only centres within two of it. Require that this polygon lie strictly inside radius $0.8$ of that centre, otherwise use the bad convention. This reproduces every good cell, since competitors farther than two cannot affect any part within radius one and a true good polygon lies in radius $0.61$. In particular a false large polygon cannot conceal a small true one. Only data within distance three of the observation point are needed. These finite geometric tests give measurable functions of the configuration. For stationary laws ties at a fixed location have probability zero by spatial averaging.

On the padded torus,
$$
 \int b\,dx +\int(1-|Q|^2)\,dx + |DQ|(\text{torus})\le C D. \tag{6}
$$
Here $|DQ|$ is the total edge length weighted by jump magnitudes, counting each interface once. Indeed $A_i\le e_i+a-3f'(6)$, so the area of all bad polygons costs at most $C\sum_i e_i$. Each perimeter is at most four times its area by the inradius. On a good polygon the six complex phases differ from any one of them by at most $C e_i$ by the gap bound, and the area and perimeter are uniformly bounded. On a good-good edge the common bond has the same sixth harmonic in opposite directions. This pays for every such jump by charging the two polygons. Bad interfaces are paid for by their perimeter. The empty case follows from $D=A$.

Straight-line translation through the periodic lift, integrating over the starting point, gives $\int |Q(x+h)-Q(x)|\,dx\le |h|\,|DQ|$ by counting crossings. For a sample of the infinite-volume law restrict to a square of side $L$ and apply the periodic construction to that restriction. The DLR identity and (2) imply $\limsup_{L\to\infty}\mathbb E D/L^2\le C/u$ at fixed $u$. The fields agree with the original fields in the interior more than three units from the boundary. Integrate over the square trimmed by $3+|h|$, take expectations, divide by its area, and send $L$ to infinity. By stationarity this gives (3) and $\mathbb E b(0)\le C/u$. The estimate for the real two-point function follows by subtracting $|Q(0)|^2$. If the law is also isotropic, $\mathbb E Q=0$ by rotation covariance.

## 6. A deterministic local crystal estimate

Write $U_s=(-s,s)^2$, $R\ge1$, and let
$$
 T=\int_{U_{20R}} b(x)\,dx.
$$
We prove the matching assertion of Theorem 3 whenever $T<t_0$, with $t$ there replaced by $T$. We first work on a large periodic lift, with the observation region well inside one period. The result applies locally to any packing by enclosing the region with a further margin of at least four and using the same periodization. All local tests inside $U_{20R}$ are then unchanged.

**Excluding holes and bad cells.** If any point of $U_{16R}$ is at distance at least $0.7$ from every centre, then a disk of radius $0.05$ around it is covered, up to null sets, by the bad region. If any centre in $U_{17R}$ is bad, its open ball of radius $1/2$ is bad. Both alternatives are excluded by a sufficiently small $t_0$. In fact every point in $U_{16R}$ has nearest distance at most $0.61$ by the good-cell bound. Moreover
$$
  \sum_{x_i\in U_{17R}} e_i\le 4T/\pi \tag{7}
$$
by the disjoint inballs.

**Recovering the mesh.** Use the planar Delaunay decomposition, triangulating cocircular faces if needed. Any triangle meeting $U_{10R}$ has empty circumdisk of radius at most $0.61$. Otherwise from a point in the triangle one can move at most one unit toward its circumcentre to find a point in $U_{16R}$ whose distance to the complement of that disk is greater than $0.61$. Four unit-separated points on such a small circle are impossible since some gap would be at most $\pi/2$. Thus all these triangles are genuine, their vertices are in $U_{12R}$, and (5) applies along each edge. The stars at vertices in $U_{9R}$ have exactly six triangles. All relevant triangles have uniformly bounded shape, diameter and inverse altitude, by (5).

Map a first triangle to a positively oriented equilateral unit triangle of the standard triangular lattice. Continue across every edge by placing the next third vertex on the other side. This gives a single continuous piecewise affine map $y$ on $U_{8R}$. In detail, continue along paths in that square off the vertices. Moving a path past an edge and back cancels. A circuit around an interior vertex also acts trivially, since six equilateral sectors make a full turn. Such circuits generate all loops in the punctured square, and the six maps agree at each omitted vertex. The affine maps agree along entire shared edges and send vertices to lattice sites.

On a triangle $\tau$ put $M_\tau=\nabla y$ and $s_\tau=\sum_{i\in\tau}e_i$. Its edge Gram matrix differs from the equilateral one by $O(s_\tau)$ by (5) and the cosine law. The edge matrices and their inverses are uniformly bounded. Thus $\mathrm{dist}(M_\tau,SO(2))\le C s_\tau$ by polar decomposition. Two consecutive affine maps agree on the unit tangent of their shared edge. Two planar rotations differ in operator norm by their difference on any unit vector. The gradient jump is therefore at most $C(s_\tau+s_{\tau'})$. Each vertex participates a bounded number of times. On $U=U_{8R}$ we obtain
$$
 |D\nabla y|(U)+\int_U \mathrm{dist}(\nabla y,SO(2))\le C T,\qquad
 \sup_{\tau,\tau'} |M_\tau-M_{\tau'}|\le C T. \tag{8}
$$
The supremum is over triangles meeting the open square. For the second estimate use a simple chain of such adjacent triangles and sum the jump bounds without repetitions. In particular $y$ is injective and uniformly close in Lipschitz seminorm to a rotation for small $T$, by integration on segments.

**Estimates at scale independent of $R$.** We include the elementary two-dimensional arguments used below. For a piecewise constant scalar function $g$ on a square of half-side $l$, its $L^2$ distance from its mean is bounded by $C$ times its total length-weighted jump. Indeed, for $g$ minus its mean the $L^1$ norm is bounded by $C l$ times that jump by connecting pairs first horizontally, then vertically and integrating. On each horizontal line bound its absolute value by its line average in absolute value plus its line variation. Do the same vertically. Multiply the two bounds and integrate. Each factor depends on just one coordinate, and the integrals of line variations are bounded by the length-weighted jump. This proves the assertion.

Apply this argument entrywise to $\nabla y$. Some rotation $P$ obeys
$$
 \|\nabla y-P\|_{L^2(U)}\le CT,\qquad
 \|\nabla y-P\|_{L^\infty(U)}\le CT.
$$
Indeed the distance of the mean from the rotation group is at most the mean deviation plus the mean distance in (8). Choose a closest rotation, then use the second bound in (8). Put $f=P^t y-x$ where $x$ denotes the position vector. Since the symmetric part of a rotation minus the identity is quadratic in its distance to the identity, we have
$$
 \|E f\|_{L^1(U)}\le C(T+T^2),\qquad E f=(\nabla f+\nabla f^t)/2. \tag{9}
$$
This follows by choosing a nearest rotation on each triangle, using (8) in $L^1$ and the last $L^2$ estimate squared. The linear $L^1$ cost in (9) is essential to avoid a loss depending on the diameter.
We give the displacement estimate explicitly. On a square $U_l$, for any continuous piecewise affine $f$ there is a rigid infinitesimal motion $b_0+\lambda Jx$, $J$ the quarter-turn, such that
$$
 \|f-b_0-\lambda Jx\|_{L^2(U_{l/2})}\le C\|Ef\|_{L^1(U_l)}. \tag{10}
$$
By scaling it suffices to prove it for $l=1$. Write $d(x,y)=|(f(x)-f(y))\cdot(x-y)|$. Integrating the line-segment formula gives $\iint d(x,y)\,dx\,dy\le C\int|Ef|$. On the first half of the segment change variables in the first endpoint, on the second half in the other endpoint, with inverse Jacobian at most four. Average over three independently chosen points $a_i$ in fixed small disks about $(-1/2,-1/2),(1/2,-1/2),(0,1/2)$. Some triple has
$\sum_{i<j}d(a_i,a_j)+\sum_i\int d(x,a_i)\,dx\le C\int |Ef|$.
On this uniformly nondegenerate triangle the three projected edge differences control the vertex values modulo infinitesimal rigid motions. To see it, interpolate the three values affinely. The three edge quadratic forms give all entries of its symmetric gradient by polarization in two edge directions, leaving its translation and skew part free. After subtracting that motion, the residual $g$ has values $O(\int|Ef|)$ at the anchors. At each $x$, its scalar products against $x-a_i$ determine $g(x)$ with bounded inverse by subtracting two pairs. Hence $\int |g|\le C\int |Ef|$.

For each of the three directions $(1,0),(0,1),(1,1)/\sqrt2$, control $|g(x)\cdot e|$ at $x\in U_{1/2}$ by $C$ times the integral of $|g|+|Eg|$ on the chord of $U_1$ through $x$ parallel to $e$. This is the line average and the fundamental theorem of calculus. At least two of the three projections have magnitude $\ge c|g(x)|$ by compactness of the unit circle. Thus $|g(x)|^2$ is bounded by a constant times the sum of products of chord integrals over distinct pairs of directions. Each product integrates to at most $C(\int(|g|+|Eg|))^2$, by changing variables to the two transverse coordinates. This proves (10).

Now take $l=8R$. By the ordinary $L^2$ Poincaré inequality $\|f-\overline f\|_{L^2(U)}\le C R T$. Subtracting means on $U_{4R}$ and using (9)–(10) shows $|\lambda|R^2\le C R T$. Normalizing $I+\lambda J$ to a rotation costs at most $C\lambda^2 R^2\le C T^2$ in $L^2(U_{4R})$. We obtain an exact Euclidean motion $p$ with
$$
  \|y-p\|_{L^2(U_{4R})}\le CT,\qquad
  \|\nabla y-\nabla p\|_{L^\infty(U_{4R})}\le CT .
$$
The triangles meeting $B_{2R}$ lie in $U_{4R}$. On each, the integral of the squared affine error bounds a fixed positive constant times the sum of its squared vertex errors, by the positive definite linear-element mass matrix and the lower area bound. Summation gives the desired squared error and a uniform bound $CT$ on $B_{2R}$.

Finally pair $x_i$ in $B_{2R}$ with $p^{-1}y(x_i)$. Every site of the transformed lattice $p^{-1}(\mathcal L)$ in $B_R$ occurs. Indeed $p^{-1}y$ differs from the identity by less than $1/2$ on the closed ball of radius $2R$ for small $T$. For any target $q\in B_R$ the map $x\mapsto q+x-p^{-1}y(x)$ takes that ball strictly inside itself and has a fixed point. A lattice point in a closed elementary equilateral triangle is one of its vertices. Injectivity gives the one-to-one pairing. This proves the deterministic assertion, including the boundary convention.

By (6) and stationarity $\mathbb E T\le C R^2/u$. Markov's inequality finishes Theorem 3. A possible choice is $t=R/\sqrt u$ in the stated asymptotic regime.

## 7. What the estimate leaves open

A demand for an entirely defect-free growing patch limits this argument. The same angular field can be controlled out to the larger scale $o(u)$ by paying jumps along lines, without matching every site. Neither estimate controls the effect of a distant orienting boundary at fixed $u$ as the distance tends to infinity. No exchange of those limits is made.

[1] Thomas Richthammer, [Translation-invariance of two-dimensional Gibbsian point processes](https://arxiv.org/abs/0706.3637), pure hard-core case. The additional literature and scope notes are in [sources.md](sources.md).
