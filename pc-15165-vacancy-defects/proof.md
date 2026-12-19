# One vacancy in the triangular packing. Intrinsic restrictions on a possible counterexample

Denis Titov · Physics Commons PC-15165

## 1. Result

Use nearest-neighbor distance one. Let $P$ be a unit-separated point set agreeing off a bounded set with the unit triangular lattice $\Lambda$ and having one fewer point inside. Call a configuration trivial if $P=\Lambda\setminus\{v\}$ for some lattice point $v$. Put
$$
 r=\max_{x\in\mathbb R^2}\operatorname{dist}(x,P).
$$
This is the radius of an empty circle of **centers**, not clearance from the disk boundaries. A maximum exists by periodicity outside a compact set.

**Theorem.** If the configuration is nontrivial then

1. $16/25<r<49/50$.
2. In any Delaunay triangulation of $P$,
$$
 2\ \le\ k:=\sum_v(\deg v-6)_+=\sum_v(6-\deg v)_+\ \le\ 6 .
$$
In particular at most twelve vertices have degree different from six.
3. Some point of $P$ is farther than $7/25$ from $\Lambda$. Moreover, if the remaining sites can be matched to $P$ by a finitely supported change after choosing the omitted site, with every old neighbor bond at most $11/10$ in the image, the configuration is trivial. This latter test requires no bound on absolute motion.

These are simultaneous necessary conditions and two rigidity criteria. They leave the strong-solidity question open. The last two tests are proved in [the mesh argument](mesh.md). The upper hole cutoff is proved [by reinsertion](insertion.md). Below we prove the intrinsic degree bounds and the lower hole cutoff. No assignments of points to sites are used for the intrinsic tests.

The problem is Conjecture 1 of [Connelly and Dickinson](https://arxiv.org/abs/1201.5965). Our starting points are the vacancy setting and local area and ray estimates of [Goel, Part II](https://doi.org/10.5281/zenodo.24569390). For detailed attribution and checks see [review.md](review.md).

## 2. Area accounting and saturation

Write $A_0=\sqrt3/4$. A triangle of side lengths at least one and circumradius at most one has angles in $[\pi/6,2\pi/3]$ by the sine law. Its largest angle lies in $[\pi/3,2\pi/3]$, so its area $A$ is at least $A_0$. Equality requires two unit sides and included angle $60^\circ$ or $120^\circ$.

For a finite modification of the lattice we may choose any straight Delaunay triangulation, triangulating empty cocircular cells by diagonals. The finite covering radius bounds the circumradii, hence also all edge lengths. Far away the triangulation is the original equilateral one. We use the elementary empty-circle characterization, including that the two angles opposite a common edge sum to at most $\pi$. Equivalently these facts follow by taking the ordinary Voronoi dual and triangulating ties. The construction is local here since all empty circles have bounded radii.

Take a large regular lattice hexagon in the unchanged part. Count every triangle inside. Each point lost in the interior reduces their number by two by Euler's formula with fixed boundary. Thus for net loss $m$,
$$
 \sum_T (A_T-A_0)=2m A_0. \tag{1}
$$
Only finitely many summands can be nonzero. The sum of $6-\deg v$ is zero by the same count, since the boundary contributions have not changed.

If an extra point can be inserted at distance at least one, insert it and keep inserting whenever possible. Only a bounded region can be used, so area comparison for disjoint radius-$1/2$ disks terminates the procedure. The resulting covering radius is strictly below one. Its triangles all have $A\ge A_0$ and $m\le0$. Equality in (1) forces $m=0$ and every triangle equilateral, since the $120^\circ$ equality triangle has circumradius one. The fixed exterior then propagates the lattice everywhere. Deleting the one inserted point gives the trivial configuration. Hence we may assume $r<1$ throughout, and the total nonnegative excess area is $2A_0$.

## 3. Paying for the angular defects

Let
$$
 D(T)=\sum_{\theta\text{ of }T}(\theta-\pi/3)_+
     =\sum_{\theta\text{ of }T}(\pi/3-\theta)_+,\quad
 b=1/2-A_0,\quad c=6b/\pi .
$$
We prove the global estimate
$$
 \sum_T(A_T-A_0)\ \ge\ c\sum_T D(T). \tag{2}
$$

For a nonobtuse face, $D\le\pi/6$. If there is one angle $\theta>\pi/3$, use $A\ge\sin\theta/2$ and the chord from $\pi/3$ to $\pi/2$. If two angles exceed $\pi/3$, let $\theta$ be the small angle, so $D=\pi/3-\theta$. For adjacent sides $s,t\ge1$, the opposite length at least one gives $st\ge 2\cos\theta$ since $s^2+t^2\le1+s^2t^2$. Thus $A\ge\sin(2\theta)/2$. On $[\pi/4,\pi/3]$ the chord gives $A-A_0\ge 2cD$. For $\theta\le\pi/4$ in a nonobtuse face the other angles $\beta,\gamma$ satisfy $\sin\beta\sin\gamma\ge\cos\theta$ (minimum at one right angle). The sine law gives $A\ge\cot(\theta)/2\ge1/2$. This proves the nonobtuse bound, including equalities by continuity.

An obtuse face with largest angle $\pi/2+x$, $0<x\le\pi/6$, has $D=\pi/6+x$. Its possible shortfall from $A_0+cD$ is at most
$$
 (1-\cos x)/2+cx\ \le\ 4b\sin x .
$$
Indeed divide by $\sin x$ and use monotonicity of $\tan(x/2)$ and $x/\sin x$ up to $\pi/6$. The opposite edge has squared length $q\ge2+2\sin x$. A payment
$$
 B(q)=\tfrac7{50}\min(1,(q-2)_+)
$$
covers the shortfall since $2b<7/50$. A face with only one squared length above 2 may request this payment across its longest edge. The adjacent face is nonobtuse **at the opposite angle** by Delaunay.

Here is why all requests can be paid together.

* A nonobtuse face with some squared length at least 2 satisfies $A\ge1/2+\sum_i B(q_i)$. Cap the squared lengths at 3. This preserves $q_i\le q_j+q_k$ and only decreases area, as is seen by moving the common cap down continuously and using the nonnegative partial derivatives of Heron's formula in the nonobtuse cone. On that cone $A$ is concave in the squared lengths. In fact $16A^2=(\sum q_i)^2-2\sum q_i^2$ is a Lorentz form and the reverse triangle inequality on its positive cone follows by Cauchy–Schwarz. On each unit subbox of $[1,3]^3$ with at least one coordinate constrained to $[2,3]$, intersect with the nonobtuse cone. At most one of its three linear side inequalities can be tight. Every vertex is therefore integral. The costs are affine on each such box. For the sorted vertices $112,122,123,133,222,223,233,333$ the values of $16A^2$ are respectively $4,7,8,11,12,15,20,27$, enough in each case by squaring. This pays even simultaneous requests, with $1/2\ge A_0+cD$ left.
* For an obtuse face with a second squared length above 2 the angle opposite that second edge is greater than $\pi/4$, by the sine law. The third angle is at least $\pi/6$, so the largest is at most $7\pi/12$. This face has $A\ge\sqrt2\sin(7\pi/12)/2>A_0+c(\pi/4)+7/50$. It can pay one request, the maximum possible since the two smaller angles cannot both exceed $\pi/4$. No request can arrive across its longest edge. It makes no request itself.

This proves (2). At a vertex of degree above six the negative angular deviations sum to at least $(\deg v-6)\pi/3$. Consequently $2bk\le 2A_0$ and $k\le6$.

## 4. At least two units of defect

Put the abstract unit equilateral metric on the same triangulation, gluing congruent triangles by their common edges. This is a complete Euclidean cone surface homeomorphic to the plane, isometric to the ordinary lattice metric in the unchanged exterior. It is proper because the modified part is compact. Away from vertices of degree different from six one can continue a Euclidean chart by unfolding. A small positive loop about a degree-$d$ vertex has rotational holonomy of angle $(6-d)\pi/3$ up to the common sign convention, fixing the developed vertex. This follows by laying out the $d$ unit sectors. A large loop has identity **Euclidean** holonomy, including translation, because the entire exterior already has the usual plane chart.

If $k=0$, development is single-valued by simple connectedness. The boundary of the large hexagon develops identically. Summing the signed areas of all developed triangles cancels the internal edges and yields the area of the hexagon, whereas their number times $A_0$ is smaller by $2A_0$. This is impossible.

If $k=1$ there are exactly two exceptional vertices, of degrees five and seven. Take a shortest path between them in this metric (compactness of bounded closed balls and passage to a limit of arclength-parametrized paths suffice). Its interior is simple and flat. Develop it starting at a base point in its interior. Its two endpoints develop to distinct points at distance equal to its positive length. The two based loops going along this arc to small circles about the endpoints, turning once and returning, have product, up to order and conjugacy, the large peripheral loop. This can be seen from the boundary of a thin neighborhood of the arc and the endpoint disks. The two rotations through opposite angles of magnitude $\pi/3$ about **different** points compose to a nonzero translation. This contradicts the exterior holonomy. Thus $k\ge2$.

## 5. The small-hole obstruction

Suppose $r\le16/25$. Every triangle angle is at least $\alpha=\arcsin(25/32)>0.89666$ and all are acute. The maximum degree is seven. By Section 4 there are at least two degree-seven vertices.

At one such vertex, list the radial lengths $x_i$ and successive angles $\theta_i$ cyclically, $i\in\mathbb Z/7$. Then
$$
 1\le x_i\le 1.28,\quad 0\le\theta_i-\alpha,\quad
 \sum_i(\theta_i-\alpha)=2\pi-7\alpha<0.007,\quad
 \theta_i\le 2\pi-6\alpha<0.904 .
$$
In particular $\cos\theta_i>0.618$ and $\cos\alpha<0.625$. Define
$$
 G_i=x_i^2+x_{i+1}^2-2\cos\alpha\,x_ix_{i+1}-1 .
$$
The rim length opposite $\theta_i$ lies between 1 and $\sin\theta_i/\sin\alpha$. By the cosine law,
$$
 -2(1.28)^2(\theta_i-\alpha)\le G_i\le
 (\theta_i-\alpha)/\sin^2\alpha .
$$
The upper bound uses $|(\sin^2)'|\le1$. Thus $\sum_i|G_i|<0.023$. Subtracting consecutive equations yields
$$
 |G_i-G_{i+1}|=|x_i-x_{i+2}|\,
 |x_i+x_{i+2}-2\cos\alpha\,x_{i+1}|\ge0.4|x_i-x_{i+2}|.
$$
Step two traverses one cycle of seven indices. Its total variation bounds twice the range, so $\max x_i-\min x_i<0.023/0.4<0.058$. Each rim length is at least one, giving
$$
 x_i x_{i+1}\ge\frac{1-0.058^2}{2(1-0.618)} .
$$
Every incident face has area at least this last bound times $(25/32)/2$, greater than $0.508$. Two distinct such stars share at most two faces. Hence at least twelve distinct faces contribute more than $12(0.508-A_0)>2A_0$ in total, impossible. This proves the strict lower cutoff.
