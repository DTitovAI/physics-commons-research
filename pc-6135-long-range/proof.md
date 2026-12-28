# A triangular crystal with an infinite first moment of attraction

## 1. Result

Use dimension two, free point positions, Euclidean distance and unordered pairs. Put
$$
 M_a(r)=e^{-2a(r-1)}-2e^{-a(r-1)},\qquad
 W_s(r)=(1+r^2)^{-s/2},\qquad V(r)=M_a(r)-cW_s(r).
$$
This is a Morse bond plus a soft-core inverse-power attraction. At $s=3$ the tail has the inverse-cube exponent. We make no microscopic identification of its strength with that of a particular material. Throughout $2<s\le3$. The tail is integrable in the plane, but its first absolute moment is infinite.

Here are explicit, deliberately small sufficient bounds. Fourier transforms use $e^{-ik\cdot x}$ and inversion uses $(2\pi)^{-2}$. Set $u(v)=\exp(-1/v)$ for $v>0$, zero otherwise, and
$$
 \chi(k)=\frac{u(4-|k|^2)}{u(4-|k|^2)+u(|k|^2-1)},\qquad
 \widehat R(k)=\chi(k)(\widehat W_s(0)-\widehat W_s(k)),\qquad H=W_s+R.
$$
For $h(t)=H(\sqrt t)$ define
$$
 B_s=\sup_{t\ge0}(1+t)^{12}\sum_{j=0}^2 |h^{(j)}(t)|.
$$
It is finite by §2. The test uses only the specified functions of $s$, with no minimizer input. The appendix gives an explicit alternative $0<c\le10^{-201}(s-2)^2$ that requires no integral evaluation.

**Theorem.** Suppose
$$
 a\ge 10^4,\qquad 0<c\le 10^{-60}(s-2)/(1+B_s).                    \tag{1}
$$
Let $\Lambda=\mathbb Z(1,0)+\mathbb Z(1/2,\sqrt3/2)$. There is a unique stationary spacing $b$ in $[1-1/(10a),1]$ for
$$
 e(v)=\tfrac12\sum_{z\in\Lambda\setminus\{0\}} V(v|z|).
$$
Write $e_*=e(b)$, $\rho=2/(\sqrt3 b^2)$. The potential is stable and every finite minimum $E_N$ is attained. For **every** sequence of free exact minimizers with $N\to\infty$, one can translate by particles and pass to a subsequence so the unscaled counting measures converge locally weakly to the counting measure of $Q b\Lambda$ for a fixed rotation $Q$. Its full translation group is precisely $Q b\Lambda$. The same conclusion holds for 0.99-separated configurations with energy $E_N+o(N)$.

There is also a sharp energy asymptotic. For $B$ the unit disk, put $R_N=\sqrt{N/(\pi\rho)}$. Then
$$
 E_N-N e_*\ \sim\ \frac{c\rho^2}{2}
 \begin{cases}
 R_N^{4-s}\displaystyle\int_B\int_{B^c}|x-y|^{-s}\,dy\,dx,&2<s<3,\\[3pt]
 4\pi R_N\log R_N,&s=3.
 \end{cases}                                                      \tag{2}
$$
The limit is at fixed positive $c$. No uniform onset in $c$ is asserted. The disk in (2) computes a coefficient. We do not assert a shape convergence theorem.

The large width parameter $a$ means a narrow well. The range in (1) is a proof of existence with a conservative quantitative test, not a practical parameter fit. The conclusion concerns a family in the written sufficient-condition question of [PC-6135](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/). The planar 12–6 Lennard–Jones checker is outside the theorem.

## 2. A positive part carrying the slow tail

Write $W=W_s$. Since $W$ is even and nonnegative, $\widehat R\ge0$ by integrating $W(x)(1-\cos(k\cdot x))$. It is continuous, supported in $|k|\le2$, and zero at zero. Also
$$
 \widehat H=\chi\,\widehat W(0)+(1-\chi)\widehat W
$$
is Schwartz. Indeed off zero each frequency derivative of $\widehat W$ decays to any order at infinity. This follows in distributions by taking sufficiently many Laplacians of polynomial multiples of $W$, giving integrable functions. Near zero $\widehat H$ is constant. Smooth radial $H$ has a smooth squared-radius profile at zero, by even Taylor expansion to arbitrary order.

For example bound $B_s$ by
$$
 10^5\left(1+\sum_{j=0}^4\sum_{m\in\{0,24\}}
 \int_{\mathbb R^2} |\partial_{k_1}^{m}[(ik_1)^j\widehat H(k)]|\,dk\right).
$$
To see this restrict $H$ to the first axis. For $r\ge1$ integrate by parts 24 times and use $\partial_t=(2r)^{-1}\partial_r$. For $0\le r\le1$ bound $h'$ by half the axis second derivative supremum and $h''$ by the fourth derivative supremum, by evenness and the fundamental theorem of calculus. In both regions the remaining weight factor is at most $2^{12}$.

Define $P=M_a-cH$, so **$V=P+cR$**. For $\mu=\sum_i\delta_{x_i}$,
$$
 \mathcal E_V(X)=\mathcal E_P(X)-cN R(0)/2+
 \frac{c}{2(2\pi)^2}\int\widehat R(k)|\widehat\mu(k)|^2\,dk.       \tag{3}
$$
Here $\mathcal E$ always omits the diagonal. The added integral is nonnegative. For $0.99\le v\le1.1$, the periodization of $R$ on $v\Lambda$ is identically zero. In fact $R=H-W$ decays integrably with a uniformly convergent lattice sum, and every Fourier coefficient vanishes since the least nonzero reciprocal length is $4\pi/(\sqrt3 v)>2$. Thus $e(v)=e_P(v)-cR(0)/2$ on this interval. The pressure equation is unchanged. This exact cancellation is why a fast-decay argument may be used even with the slow tail.

## 3. Attainment and separation

The potential extends continuously to zero. It is negative for $r\ge1$, and has a single minimum. For $0<r<1$ the magnitude $2a e^{a(1-r)}(e^{a(1-r)}-1)$ of the negative Morse derivative decreases at logarithmic rate at least $2a$. The positive derivative of $-cW$ has logarithmic derivative $1/r-(s+2)r/(1+r^2)>-3$. Their ratio crosses one exactly once. Both derivatives are positive beyond 1.

Allow coincidences temporarily. In a finite configuration let $m$ be the largest number of points including multiplicities within 0.99 of one particle, counting itself. About any particle the annulus $[j,j+1)$ contains at most $10^3(j+1)m$ particles. Cover by grid squares of side $1/2$, each containing at most $m$, using the annulus enlarged by one to count squares. Total negative interaction seen by this particle is below $10^6 m$. Indeed the Morse negative part is at most 1 up to radius 2 and at most $2e^{-a(j-1)}$ for $j\ge2$, while the other term is at most $c\min(1,j^{-s})$ for $j\ge1$ and $c$ in the innermost ring. Use $\sum_{j\ge1}j^{1-s}\le1+1/(s-2)$.

If $m\ge2$, a center attaining $m$ has positive interaction sum, since each of its $m-1$ close pairs contributes more than $10^9$. Deleting such particles for this estimate proves stability by reduction to $m=1$. Attainment in the extended space follows by induction. Two smaller minimizers placed far apart give strict subadditivity since all cross terms are negative. In a minimizing sequence take a subsequence on which every pair distance has a finite or infinite limit. More than one finite-distance component would contradict strict subadditivity. The remaining case is compact after translation. Finally a minimizing configuration cannot have a particle with positive interaction sum, by moving it to large distance. Thus all its distances exceed 0.99.

## 4. The relaxed length and its quadratic cost

Use squared lengths $g(t)=P(\sqrt t)$, $q=b^2$ and write
$$
 w(t)=\tfrac12\sum_{z\in\Lambda,\ |z|>1} g(t|z|^2),\qquad
 e_P(\sqrt t)=3g(t)+w(t).
$$
For $\sqrt t\ge1.1$,
$$
 \sum_{j=0}^2 |g^{(j)}(t)|\le\eta(1+t)^{-12},\qquad \eta=10^{-50}. \tag{4}
$$
For the Morse terms use $10a^2 e^{-a(r-1)}$ before weighting. The weighted upper bound decreases in $r\ge1.1$ and $a\ge10^4$, and (1) controls the rest. Thus on $0.99\le\sqrt t\le1.1$ each of $w,w',w''$ is bounded by $10^9\eta$. Indeed outside the first shell $|z|\ge\sqrt3$, and there are at most $100 L^2$ vectors per dyadic shell $L\le |z|<2L,\ L=1,2,4,\ldots$, by disjoint half-unit disks.

For $0.99\le r\le 1+1/(10a)$ the Morse second derivative in $t$ is
$$
 \frac{a^2 y(2y-1)}{2r^2}-\frac{a y(1-y)}{2r^3}>a^2/5,\qquad y=e^{-a(r-1)}.
$$
At $r=1-1/(10a)$ the first derivative $a y(1-y)/r$ is below $-a/10$. At $r=1$ the full lattice energy of $V$ has positive derivative by the pair signs, with absolute convergence of the differentiated sum. Together with (3) this proves existence and uniqueness in the stated interval. In particular
$$
 3g'(q)+w'(q)=0,\quad |g'(q)|<10^{-40},\quad -1-10^{-60}\le g(q)\le -1+10^{-40}.
$$
For the upper bound compare $3g+w$ at $q$ and 1. Throughout $0.99\le r\le1.1$,
$$
 g(r^2)\ \ge\ g(q)+g'(q)(r^2-q)+\tfrac1{10}(r^2-q)^2.            \tag{5}
$$
Up to $1+1/(10a)$ use the second derivative. Beyond it $M_a(r)+1\ge(1-e^{-1/10})^2>0.009$ while $|r^2-q|<0.211$.

## 5. Flat charts away from missing contacts

From here on $X$ is 0.99-separated. Use all pairs of length at most 1.1 as edges $\mathcal B$. Set
$$
 D=3N-\#\mathcal B,\qquad d_e=|e|^2-q,\qquad S=\sum_{e\in\mathcal B}d_e^2 .
$$
Every diameter disk of such an edge is strictly empty of other points, since any point in it is within $1.1/\sqrt2$ of some endpoint. The graph is therefore contained in any Delaunay triangulation, including after triangulating cocircular faces. Every short degree is at most six. Indeed two incident edges have angle at least $2\arcsin(0.99/2.2)>2\pi/7$, by the cosine rule (the largest possible cosine is at both radii 1.1). Thus $2D$ is the sum of short degree deficiencies.

Mark deficient vertices, convex-hull boundary vertices, and endpoints of all added triangulation edges. There are at most $6D$ marks. For a noncollinear cloud with $h_0$ boundary vertices, Euler gives $3N-3-h_0$ triangulation edges, so $h_0\le D$ and there are at most $D$ added edges. For collinear clouds mark all vertices and use no triangles. In all cases a disk of radius $T\ge1$ contains at most $20 T^2$ particles by packing.

Here and below a clean disk about a particle means it contains no mark. We spell out the local coordinates because a neighborhood in the sample need not extend to a single crystal. If $B(x,1000L)$ is clean, $L\ge1$, then on the physical disk $B(x,200L)$ the triangulation can be developed into unit equilateral triangles. To see coverage, follow a generic segment from $x$ through successive faces. Each next face has an edge with both ends unmarked near the segment, and all edges incident to either end are short. Hence the new face has diameter at most 1.1, the induction continues and no hull edge is encountered. Pass to limits for segments through vertices. All interior vertices have valence six. Assign one face, continue by edge reflections, and use simply connectedness of the disk. A loop around a single vertex has trivial continuation by the six triangles, and such loops generate the possible obstructions on the punctured disk. Equivalently homotopies of crossing paths add only a backtrack or one circuit of a vertex. This gives a local homeomorphism $G$, with $G(x)=0$, unique up to lattice symmetries.

The singular values in both directions lie in $[1/2,2]$. For the map from a reference face to a physical face the Gram matrix in the two unit edge directions has diagonal entries in $[0.9801,1.21]$ and off-diagonal in $[0.3751,0.7200]$. It lies between $1/4$ and 4 times the reference Gram matrix by diagonal dominance of the differences. Straight radial segments to $|z|<50L$ lift uniquely from $x$, since lift lengths are at most twice the template lengths and cannot reach the boundary. These lifts depend continuously on their endpoints by a finite chain of local inverse charts along each compact lift. Their endpoints define an inverse branch $F$ on this template disk. Every physical point within $20L$ belongs to the branch, by applying $G$ to its segment from $x$ and using uniqueness of lifting. In particular the two descriptions agree, and
$$
 \tfrac12|z|\le |F(z)-x|\le2|z|
$$
there and for all template points in the branch, using the segment bound for $G$ on the physical disk. Vertices correspond in both directions. The scales based at $x$ are consistent after choosing the same initial face. We only need this local construction.

## 6. The non-neighbor sum and the linear term

We claim
$$
 \left|\sum_{\{i,j\}\notin\mathcal B,\ i<j}P(|x_i-x_j|)-N w(q)-
             \tfrac13 w'(q)\sum_{e\in\mathcal B}d_e\right|
       \le 10^{35}\eta(D+S).                                      \tag{6}
$$
Use ordered starts with weight $1/2$. In the shell $L\le|z|<2L,\ |z|>1$ use the template endpoints $F(z)$ whenever the start $x$ has a clean $1000L$-disk. They give distinct non-neighbors. Indeed all short neighbors correspond exactly to the six unit directions by the local fan. For each start let $L_0$ be the first failed scale. Every physical non-neighbor at distance less than $L_0/2$ is already included by §5, using the last successful chart if one exists. When $L_0=1$ the assertion is vacuous. There are marks in any nonempty finite configuration.

At most $2\cdot10^8 L^2D$ starts fail at a given scale. The omitted physical sum at one start is bounded in absolute value by $10^{10}\eta L_0^{-22}$, by packing in shells of radii $2^j L_0/2$ and (4). The missing ideal constant at a failed scale is at most $100\eta L^{-22}$ per start. Thus both costs together are below $10^{20}\eta D$.

For a retained pair set $t_z=|F(z)-F(0)|^2$ and let $A(u)$ be the affine gradient of $F$ along the straight template segment at $uz,\ 0<u<1$. On a side use either incident face, since the tangential image agrees. Then
$$
 t_z-q|z|^2=\ell_z-\nu_z,\quad
 \ell_z=\int_0^1 z^T(A(u)^TA(u)-qI)z\,du,\quad
 \nu_z=\int_0^1|A(u)z|^2\,du-\left|\int_0^1 A(u)z\,du\right|^2.      \tag{7}
$$
This is an exact identity. The linear form $\ell_z$ in the edge variables $d_e$ uses only edges in the physical $10L$-disk. On a face, write $z=\alpha v+\beta w_0$ in unit edge directions based at a vertex. Its contribution before multiplying by the parameter length is
$$
  (\alpha^2+\alpha\beta)d_v+(\beta^2+\alpha\beta)d_{w_0}
                      -\alpha\beta d_{v-w_0}.
$$
This follows by polarization. We use edge names for the corresponding physical edges. The coefficient absolute sum after integration is at most $100 L^2$, since each coordinate is at most $2|z|/\sqrt3$ in magnitude. The formula on a side reduces to the single side term.

Let $S_{x,L}$ sum $d_e^2$ over edges with both ends in $B(x,10L)$. Then
$$
 0\le\nu_z\le10^{12}L^6 S_{x,L},\qquad
 \big|t_z-q|z|^2\big|^2\le10^{14}L^8 S_{x,L}.                            \tag{8}
$$
For details, $\|A^TA-qI\|\le 10\sqrt{S_{x,L}}$ by the three entries in the edge basis and its inverse norm $\sqrt2$. By polar decomposition $A$ differs from $b$ times a rotation by at most $20\sqrt{S_{x,L}}$, choosing oriented charts. Rotations on adjacent faces then differ after multiplication by $b$ by at most $40\sqrt{S_{x,L}}$, since the gradients agree on their common unit edge and the norm of a difference of planar rotations is attained on every unit vector. Along the segment there is an edge-adjacent chain of at most $10^3 L^2$ faces, inserting fans at vertices. Indeed faces meeting the segment are in the template disk of radius $2L+1$, with area $\sqrt3/4$ each. All their vertices map within $10L$. Thus gradients differ from a common $bQ$ by at most $10^5 L^2\sqrt{S_{x,L}}$. This proves the variance bound. Using also $\nu_z\le16 L^2$ and the coefficient bound for $\ell_z$ gives the second estimate.

In Taylor expansion about $q|z|^2$, both radii and the intermediate ones are at least 1.1 and at least $L/2$. Equations (4), (7), (8) give
$$
 |g(t_z)-g(q|z|^2)-g'(q|z|^2)\ell_z|\le10^{23}\eta L^{-16} S_{x,L}.
$$
There are at most $100L^2$ endpoints per start, and each edge belongs to at most $2000L^2$ such disks. Summing costs below $10^{29}\eta S$.

It remains to count the first-order terms. On the infinite template, including the factor $1/2$, the coefficient of each unoriented edge in one shell is the same by translation and sixfold rotation. It is $w_L'(q)/3$, with $w_L$ the shell part of $w$. Indeed set every edge variable to 1. The resulting metric increment is the identity on each face, so $\ell_z=|z|^2$. Summing per fundamental cell gives $w_L'(q)$, with three undirected edge representatives per cell. This accounting can equally be done on a template torus of period $100L$.

If one endpoint of a physical edge is farther than $2000L$ from every mark, all contributing starts and paths occur exactly in that chart. In detail, any contributing path has its start within $10L$ physically or within $2L+1$ in the template. In the chart based at that endpoint all such starts are included, all pass the clean test, and their path faces stay inside the common branch. Coordinates on overlaps agree up to a lattice isometry by continuation from the start. The complete shell is invariant under that isometry. Thus the coefficient is exact. There are at most $10^{10}L^2D$ exceptional edges by packing and degree. Even there the absolute sum of actual and ideal coefficients per edge is at most $10^9\eta L^{-18}$, by the counts of starts and endpoints above, the $100L^2$ coefficient bound and $|g'(q|z|^2)|\le2\eta L^{-24}$. Use $|d_e|<1$ and sum over dyadic scales. This proves (6) with room to spare.

Combining (5) and (6), the linear coefficient cancels by §4. The missing edges cost $-g(q)D$. We have proved for every such configuration
$$
 \mathcal E_P(X)-N e_P(b)\ \ge\ (D+S)/20.                          \tag{9}
$$
In particular (3) now gives both a defect cost and a nonnegative Fourier energy above $N e_*$. No global comparison to a single oriented lattice was imposed.

## 7. Upper bound and local crystallization

For a set $A$ of finite area and an integrable nonnegative kernel $J$ write
$$
 \mathcal P_J(A)=\int_A\int_{A^c}J(x-y)\,dy\,dx .
$$
Use the $N$ innermost sites of $b\Lambda$, breaking ties arbitrarily. The union $U_N$ of their lattice cells differs from $B_{R_N}$ only in a fixed-width annulus, since the cells have equal areas and bounded diameter. The excess over $N e_*$ equals minus half the sum of $V$ over pairs from occupied to unoccupied lattice sites, each such pair counted once. Consequently
$$
 E_N-N e_* \le \tfrac{c\rho^2}{2}\mathcal P_W(B_{R_N})+O(R_N).     \tag{10}
$$
Here are the estimates. For a displacement $v\ne0$ at most $C R_N(1+|v|)$ occupied sites cross the boundary under translation by $v$, by annular area for $|v|\le R_N$ and the count $N$ otherwise. This pays for the exponentially decaying Morse part. Replacing $W(v)$ by its average between the two cells costs at most $C(1+|v|)^{-s-1}$ per crossing, with finite weighted sum since $s>2$. Integration converts cell averages to $\rho^2\mathcal P_W(U_N)$. Changing the set costs at most twice $\|W\|_1$ times the area of the symmetric difference before the density factor.

For either $J=W$ or $J=W_K=\min(W,W(K))$ with any fixed $K>1$,
$$
 \mathcal P_J(B_R)\sim
 \begin{cases}
 R^{4-s}\mathcal P_{|\cdot|^{-s}}(B),&2<s<3,\\
 4\pi R\log R,&s=3 .
 \end{cases}                                                      \tag{11}
$$
In the first case scale and use dominated convergence. The crossing area at unit radius under a translation of length $t$ is $O(\min(t,1))$, so the homogeneous integral is finite. For the second case the crossing area at radius $R$ is $2Rt+O(t^3/R)$ for $t\le R$ by disk overlap. Integrate against $2\pi t J(t)\,dt$. The error, the tail beyond $R$, and any fixed bounded interval of radii cost $O(R)$. The main integral uses $\int_1^R t^2 J(t)\,dt=\log R+O(1)$.

By (3), (9)–(11), $D+S=o(N)$ for minimizers, also for the separated near-minimizers in the theorem. This already proves the local claim. Indeed for any fixed $L$ all but $o(N)$ starts pass the chart test. The average local squared-length error in their $100L$-disks tends to zero by packing. Choose centers with clean radii tending slowly to infinity and vanishing local total squared error by a diagonal choice. Pass to a subsequence where the first oriented edge converges. On each fixed template ball, the face gradients tend to $b$ times the same limiting rotation by the adjacent-face estimate of §6. Conversely every point of the sample in any fixed physical ball is in that branch with bounded template coordinate by §5. Thus the translated measures converge on compactly supported continuous tests, without rotating or rescaling the samples. The limit includes the origin. Every period must translate the origin to another site and every site is a period.

## 8. Comparing the slowly varying density with occupied area

We prove the additional estimate needed for sharpness of (10). Choose a nonnegative radial Schwartz function $\phi$ of integral one with $\widehat\phi$ supported in $|k|\le1$. For instance square the inverse transform of a real radial smooth bump in the half-unit disk and normalize. Let $f=\phi*\mu$, and let $A$ be the union of all triangles of the triangulation whose three edges belong to $\mathcal B$. Then
$$
 \|f-\rho\,1_A\|_2^2\le C(D+S),\qquad
 \big||A|-N/\rho\big|\le C(D+\sqrt{NS}).                          \tag{12}
$$
Constants from here on can depend on the fixed interaction and smoothing function. For area, the face count is $2N+O(D)$ by Euler, since each added edge touches at most two faces. Each retained area differs from $\sqrt3 b^2/4$ by at most $C\sum_{e\subset T}|d_e|$ by the Gram bounds. Apply Cauchy–Schwarz. The collinear case also satisfies the estimate.

For the norm, the full sum of $\phi$ on any translated and rotated $b\Lambda$ is the constant $\rho$ by periodization. Split $\phi=\sum_L\phi_L$ with radial smooth cutoffs at dyadic radii, $L\ge1$, each supported in $|x|\le 2L$ with supremum and gradient bounded by $C_m L^{-m}$ for every $m$. Use differences of successive dilations of a bump equal to one on the unit disk and zero beyond 2, including the initial bump. For $y$ in the interior of a retained triangle, assign that triangle a vertex $x$ once and for all. If the $1000L$-disk at $x$ is clean, compare
$$
 \sum_i\phi_L(y-x_i)
 \quad\text{with}\quad
 \sum_{v\in\Lambda}\phi_L(b(G(y)-v)).
$$
Use the same initial face for every successful scale. For failed scales the template argument $G(y)$ still denotes the coordinate in the initial face sent affinely to its unit template. Hence the comparison sums over all $L$ add to $\rho$ pointwise.

On a clean disk all sites contributing on either side occur among $|v|\le 8L$. The face-chain estimate from §6 applied on this larger fixed multiple of $L$ gives a rotation $Q_x$ with
$$
 |F(v)-y-bQ_x(v-G(y))|\le C L^3 \sqrt{S'_{x,L}},
$$
where $S'_{x,L}$ counts both ends within $30L$. Indeed there are $O(L^2)$ faces in this patch, and integration of the gradient error costs a further $O(L)$. Thus radiality and the derivative bound give an error at most $C_m L^{5-m}\sqrt{S'_{x,L}}$. Since $\sum_x S'_{x,L}\le C L^2 S$ and the total area assigned to each $x$ is bounded, the corresponding $L^2$-norm is at most $C_m L^{6-m}\sqrt S$. On failed triangles both sums are bounded by $C_m L^{2-m}$ and their total support there has area at most $C L^2 D$. Outside $A$ the same bound applies to the physical sum alone. Its support there has area at most $C L^4 D$, since any contributing site must fail the chart test, or its entire $2L$-disk would lie in $A$. Summing norms with $m=12$ proves (12).

## 9. Sharp lower bound

For real $p\in L^2$ and even integrable $J\ge0$ put
$$
 \mathcal Q_J(p)=\tfrac12\iint J(x-y)(p(x)-p(y))^2\,dx\,dy .
$$
Its Plancherel multiplier is $\widehat J(0)-\widehat J(k)$, and
$\mathcal Q_J(1_A)=\mathcal P_J(A)$. Since $|\widehat\phi|^2\le\chi$, (3) and (9) give
$$
 \mathcal E_V(X)-N e_*\ge (D+S)/20+(c/2)\mathcal Q_W(f).
$$
Fix $0<\delta<1$ and use $W_K\le W$. The elementary square inequality and (12) give
$$
 \mathcal Q_W(f)\ge
 (1-\delta)\rho^2\mathcal P_{W_K}(A)
 -2 C\delta^{-1}\|W_K\|_1(D+S).
$$
Here $\mathcal Q_{W_K}(p)\le2\|W_K\|_1\|p\|_2^2$. The norm $\|W_K\|_1\to0$ by dominated convergence. Choose $K$ sufficiently large at fixed $\delta$, independently of $N$, to absorb the error in the defect cost. The Riesz rearrangement inequality gives
$\mathcal P_{W_K}(A)\ge\mathcal P_{W_K}(B_{\sqrt{|A|/\pi}})$, since the self-interaction is maximized by a disk and $W_K$ is radially nonincreasing. By (12) and §7 the new radius is $R_N(1+o(1))$ on minimizers. Apply (11), first with this fixed $K$, then let $\delta\downarrow0$. This matches (10) and proves (2).

In fact on exact minimizers one also has
$$
 D+S=o(E_N-Ne_*).
$$
To see this, at fixed $\delta$ choose $K$ so large that at least $(D+S)/40$ remains in the lower bound. After division by the right side of (2), the limsup of the relative defect cost is at most $\delta$. Let $\delta$ decrease to zero.

The capping step matters. Removing short radii with a hard inner cutoff instead could destroy radial monotonicity. Using only the finite first moment of a surrogate would also lose the leading term in (2).

## 10. Context and limits

- [Blanc and Lewin, §2](https://arxiv.org/abs/1504.01153) review the broader crystallization question. [Theil (2006)](https://doi.org/10.1007/s00220-005-1458-7) is the planar steep-well antecedent. [Bétermin, De Luca and Petrache](https://arxiv.org/abs/1907.06105) consider selection of the square lattice. We give the geometric estimates above rather than assuming a transfer from an energy limit to local convergence.
- [Kubin and Ponsiglione, introduction and §4](https://arxiv.org/abs/2004.06820) already connect Riesz attraction and hard-sphere packing with a fractional perimeter and round macroscopic shapes. We make no claim of priority for that connection. Here the core is a fixed smooth pair interaction, microscopic triangular order has to be proved, and we also treat the logarithmic endpoint. Section 9 only needs the classical Riesz rearrangement inequality.
- Positive Fourier remainders are a standard energy-bound device, see e.g. [Cohn and Kumar](https://arxiv.org/abs/math/0607446). Here the multiplier vanishes at zero and on every nonzero reciprocal site over a spacing interval. It need not minorize the whole potential by itself. Its retained small-frequency part controls a nonlocal perimeter.
- [Earlier rectangular work, #9436](https://github.com/OpenRSI-Foundation/physics-commons/issues/9436) used two adjustable spacings and fast tails. [#931](https://github.com/OpenRSI-Foundation/physics-commons/issues/931) is a three-dimensional multiscale precedent. [#6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981) describes a triangular criterion assuming a decay exponent above three in its stated condition C1. Here the first moment diverges, the $O(\sqrt N)$ comparison fails by (2), and the Morse attraction is supplemented by a single inverse-power term without a cutoff. These comparisons describe scope, not independent validation of those submissions.
- The core remains steep, the tail strength is restricted and the argument is planar. It does not classify general interactions or resolve three-dimensional crystallization.


## Appendix. A numerical sufficient condition without a supremum

One may simply take $0<c\le10^{-201}(s-2)^2$ in (1). This extremely conservative option only exhibits parameters. We verify $B_s\le10^{140}/(s-2)$.

First write $\chi$ as a function of $v=|k|^2$. For $0\le j\le24$ the absolute normalized derivatives $|u^{(j)}|/j!$ are bounded by $72^j$. For $t>0$ use the Cauchy circle of radius $t/2$ about $t$, on which $\operatorname{Re}(1/z)\ge2/(3t)$. Maximize $(2/t)^j e^{-2/(3t)}$ for $j>0$. At zero all derivatives vanish. The denominator defining the cutoff is greater than $1/2$ since one argument is at least $3/2$. The quotient has normalized derivatives in $v$ bounded by $1000^j$. Indeed in the product identity for numerator, denominator and quotient the induction factor for $j\ge1$ is at most
$2(72/1000)^j+4\sum_{\ell\ge1}(72/1000)^\ell<1$.
On the transition annulus substitute $2k_1 z+z^2$ into the finite Taylor polynomial through order 24. At $|z|=10^{-4}$ its absolute majorant sums to less than 2 since $|k_1|\le2$. Thus the normalized $k_1$ derivatives are at most $2\cdot10^{4j}$. This argument uses only finite jets of the smooth cutoff.

Let $r=|k|$ and $p=s/2$. Gaussian integration gives
$$
 \widehat W(k)=\frac{\pi}{\Gamma(p)}\int_0^\infty e^{-t-r^2/(4t)}t^{p-2}\,dt,
 \qquad \widehat W(0)=\frac{2\pi}{s-2}.
$$
For $r\ge1$, vary $k_1$ by a complex $z$ with $|z|\le1/4$. The real part of the new squared radius is at least $7r^2/16$. Since $t/2+7r^2/(64t)\ge r/3$, the modulus of the transform in this disk is at most $2\widehat W(0)e^{-r/3}$, by scaling the remaining $e^{-t/2}$ integral. Thus for $0\le j\le4$ the normalized derivatives of order $\ell\le24$ of $(ik_1)^j\widehat W$ are bounded by $2\cdot4^\ell(1+r)^4\widehat W(0)e^{-r/3}$. For the constant transform $\widehat W(0)$ use the same estimate without the exponential. Combining by the product rule in §2, the absolute integrands there, for derivative orders 0 and 24, are bounded by
$$
 \frac{10^4\cdot24!\,10^{96}}{s-2}(1+r)^4
                  (1_{\{r\le2\}}+e^{-r/3}).
$$
Inside $r<1$ only the constant transform occurs. The integral of the last two factors is below $10^7$ by expanding the polynomial. Using the ten terms in §2 gives the announced bound. No numerical quadrature is needed.
