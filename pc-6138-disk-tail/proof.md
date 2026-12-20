# A fixed planar well with every stable power tail

Denis Titov · Independent researcher · [PC-6138](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6138)

## 1. Result

The question in [Blanc and Lewin, Section 1.4, (14)](https://arxiv.org/pdf/1504.01153#page=7) asks for sufficient conditions ensuring a bounded, compactly supported macroscopic density of total mass one. We give a class of such laws in the plane. We also determine the density on the occupied region, prove an all-particle diameter estimate, and identify a regime of round drops with quantitative error estimates.

Put $h=1/100$, $a=\sqrt{3}/2$ and let $\Lambda$ be the triangular lattice of spacing one. The potential is fixed as $N$ grows:
$$
 V(r)=+\infty\quad(0\le r<1),\qquad
 V(r)=-\big(1-(r-1)/h\big)_+-\epsilon W(r)\quad(r\ge1).
 \tag{1}
$$
Use a radial, nonnegative, nonincreasing $C^3$ function $W$ on the plane, positive at every finite radius. Only its values at and above one enter (1). Assume
$$
 \Delta W(r)>0\quad(r>1+h),\qquad
 \sum_{R=2,4,8,\ldots}R^2 A_R<\infty,\qquad
 A_R=\max_{0\le k\le3} R^k\sup_{R/2\le |x|\le 2R}|D^k W(x)| .
 \tag{2}
$$
Here and below $W(r)$ also denotes the radial profile. Write $L=\sqrt N$, $B$ for the centered disk of area $a$, $T_W=\sum_{z\in\Lambda\setminus\{0\}}W(z)$, and
$$
 P_W(U)=\int_U\int_{\mathbb R^2\setminus U}W(x-y)\,dy\,dx,\qquad
 e=-3-\tfrac12\epsilon T_W .
$$
The inside-core extension only affects the error at surface order. Throughout, ordinary perimeter is written $\operatorname{Per}$.

**Theorem.** For each such $W$ there is $\epsilon_0(W)>0$ such that for every fixed $0<\epsilon<\epsilon_0(W)$ the following hold.

1. The minimum $E_N$ of the unordered pair sum is attained and the potential is stable. Every minimizer has diameter at most $C L$. Its empirical probability, scaled by $1/L$ and translated, converges along subsequences to $a^{-1}{\bf1}_F\,dx$ for a bounded set $F$ of area $a$ and finite perimeter. This accounts for the entire mass. In particular the density where occupied is $2/\sqrt{3}$.
2. For constants $0<c<C$ independent of $N$,
$$
 c L\le E_N-eN-\frac{\epsilon}{2a^2}P_W(LB)\le C L . \tag{3}
$$
In particular $e$ really is the limiting energy per particle, since $W$ is integrable and $P_W(LB)/L^2\to0$ by translation continuity and dominated convergence.
3. If $\int_1^\infty r^2 W(r)\,dr=\infty$, the **whole sequence**, with suitable translations, converges to $a^{-1}{\bf1}_B\,dx$. The detailed conclusions for inverse powers below include rates.

**Power tails.** Take $W(r)=r^{-s}$ for $r\ge1$. For $r\le1$ use
$$
 W(r)=\sum_{k=0}^3\frac{(s/2)_k}{k!}(1-r^2)^k,
$$
where $(q)_k$ is the rising factorial. This matches three derivatives, is decreasing, and $\Delta W=s^2 r^{-s-2}$ beyond one. Every $s>2$ satisfies (2). For each such $s$ choose the strength sufficiently small depending on $s$. No uniformity as $s\downarrow2$ is asserted. In this model the range is sharp for **stability**. For $0<s\le2$ a square patch of the unit square lattice has per-particle energy unbounded below as its side grows. Each interior site in the middle quarter by area sees at least a constant times $k$ sites at distance at most $\sqrt2 k$ on each square shell of radius $k$ up to one quarter of the side. The sum of $k^{1-s}$ diverges. This does not assert noncompactness in the unstable range.

For $2<s\le3$ the limit is a disk. More precisely let $\Omega$ be the union of closed unit disks centered on the particles. The minimum symmetric difference in area between $\Omega/L$ and a translate of $B$ satisfies
$$
 \inf_b |(\Omega/L)\triangle(B+b)|\ \le\
 \begin{cases}
 C L^{-(3-s)/2},&2<s<3,\\
 C(\log L)^{-1/2},&s=3
 \end{cases}\qquad(L\ge2). \tag{4}
$$
The same orders hold for bounded Lipschitz distance of the empirical probability, using the indicated translations. In addition,
$$
 E_N-eN =
 \begin{cases}
 \dfrac{\epsilon}{2a^2}L^{4-s}\displaystyle\int_B\int_{B^c}|x-y|^{-s}\,dy\,dx+O(L), &2<s<3,\\[4pt]
 \dfrac{\epsilon}{a^2}\operatorname{Per}(B)L\log L+O(L), &s=3,\\[3pt]
 \Theta(L),&s>3 .
 \end{cases} \tag{5}
$$
The constants can depend on the potential. For $s>3$ we leave the shape and surface coefficient open. The bounds in (4) concern area and measures. No rate of Hausdorff convergence, exact microscopic crystallization or optimality of these rates is claimed.

For $2<s\le3$ the disk conclusion also holds for configurations whose energy exceeds the minimum by $o(L^{4-s})$ below three or $o(L\log L)$ at three. See [Section 8](shape.md) for a quantitative bound allowing outliers.

The short-range law, local defect and star-transport idea are from [QingyunQian, #3140](https://github.com/OpenRSI-Foundation/physics-commons/issues/3140), which states the diameter and compactness result for $s>6$. A distinct approach in [#3755](https://github.com/OpenRSI-Foundation/physics-commons/issues/3755) already gives round macroscopic aggregates in other classes and for a sufficiently small excess over the dimension under much more general short-range assumptions. The key here is to retain the **actual continuum cut energy** and bound the residual at surface order throughout the stable power range. See [comparisons](review.md).

## 2. Geometry and the estimate to be proved

Consider any finite set $X=\{x_1,\dots,x_N\}$ of separation at least one. Call two sites neighbors at distance at most $1+h$, and put
$$
 d_i=6-\deg i+\sum_{j\sim i}(|x_i-x_j|-1),\qquad D=\sum_i d_i .
$$
The angle between consecutive neighbor rays is at least $\arccos((2(1+h)^2-1)/2)>2\pi/7$ by the cosine rule. Thus every $d_i$ is nonnegative and an incomplete star costs at least one. The short-range energy is at least $-3N+D/2$ by counting missing neighbors and using $h^{-1}\ge1$.

Let $C_i$ be the Voronoi cell at $x_i$ clipped by the closed unit disk about $x_i$. The cells have disjoint interiors and cover $\Omega$ up to ties of area zero, since a point in the union is at distance at most one from a nearest site. Let $H$ be the centered unit triangular Voronoi hexagon of area $a$ and circumradius $1/\sqrt3$.

For some small absolute $\delta>0$, at a site with $d_i<\delta$ there is a rotation $U_i$ aligning one ray such that all six step vectors differ by at most $C d_i$ from the rotated regular star. Indeed the smooth cosine-rule lower bound for each gap gives $\pi/3-C d_i$ and their sum gives the corresponding upper bound. The six bisectors alone bound a hexagon inside the disk of radius $0.60$ if $\delta$ is small enough. Their consecutive intersections vary Lipschitzly near the regular star, since the angles stay away from zero and the other inequalities are strict at each unperturbed vertex. No further site cuts this hexagon. In fact an additional site at distance $1\le r\le1.2$ would have squared distance at most $r^2+1-\sqrt3 r+O(\delta)<1$ to a neighbor, by the nearest ray. Consequently, writing $H_i=U_i H$,
$$
 |(C_i-x_i)\triangle H_i|\le C d_i .
 \tag{6}
$$
This follows for example by covering the displaced edges by strips of width $C d_i$. For $d_i\ge\delta$ use any rotation and enlarge $C$ since both sets lie in a fixed disk. Area, first moment and second moment differ from those of $H_i$ by $O(d_i)$. The first moment of $H_i$ vanishes, and its second moment is $\mu I$ with the **same** $\mu$ for every rotation.

In particular
$$
 \big||\Omega|-aN\big|\le C D,\qquad \operatorname{Per}(\Omega)\le C D. \tag{7}
$$
For the second assertion, each point of the boundary must be at distance one from a nearest site, whose clipped cell therefore cannot have $d_i<\delta$. Count at most one circumference per such site. The same argument implies that any ball centered at $x_i$ with only good sites in a buffer of thickness two is covered by $\Omega$ if all sites throughout the ball are good. Otherwise a radial segment would meet an exposed point. Also $|\Omega|\ge\pi N/4$ by packing the disjoint radius-$1/2$ disks. Isoperimetry gives $D\ge cL$.

**Continuum comparison.** Uniformly over all such sets, including disconnected configurations,
$$
 \left|\sum_{i\ne j}W(x_i-x_j)-N T_W + a^{-2} P_W(\Omega)\right|\le C_W D . \tag{8}
$$
This uses an ordered sum. The estimate is two-sided. [Sections 3–4](comparison.md) prove it by a shifted quadrature estimate. [Sections 5–7](shape.md) deduce the theorem and rates.
