# A large empty circle forces a lattice vacancy

Use the definitions and area accounting in [the main argument](proof.md). Suppose a nontrivial configuration exists and its largest empty radius $r$ is at least $r_0=49/50$. We already have $r<1$. Insert a point $y$ at a maximizer of the distance to the centers, and triangulate the augmented set by Delaunay. The minimum distance is now $r$, the covering radius at most $r$, and the net loss of points is zero. Call the triangles containing $y$ the star and let their number be $m$. Other triangles are called exterior. After division of lengths by $r$, all triangles have sides at least one and circumradius at most one. In actual units exterior triangles already have these two properties.

Recall $A_0=\sqrt3/4$, $b=1/2-A_0$ and $c=6b/\pi$. By (1) in the main argument,
$$
 \sum_{\rm star}(A/r^2-A_0)+\sum_{\rm exterior}(A-A_0)/r^2
   = m B_0,\qquad B_0=A_0(r^{-2}-1)<0.018 . \tag{1}
$$
Every term is nonnegative. All angles are at least $\pi/6$, so $m\le12$.

## 1. Long edges and the degree at the inserted point

In any units where the sides are at least one and the circumradii at most one, a Delaunay pair sharing an edge $l\ge\sqrt2$ has combined area at least 1. One opposite angle is nonobtuse, giving at least $\sqrt{l^2-1}/2$ for that face. Drop the altitude to the edge, with foot coordinate $s$ from an endpoint. If outside the edge the height is at least $l/\sqrt3$ by the far endpoint angle, and $l^2/3>1-1/l^2$. If inside, reflect so $s\le l/2$. Its square is at least $\max(1-s^2,s(l-s))$ by separation and the nonobtuse opposite angle. The minimum is $1-l^{-2}$ at $s=1/l$.

The other face has area at least $A_0$. If $l\ge\sqrt3$ the pair bound follows already. For $\sqrt2\le l\le\sqrt3$ its area is at least $l\sqrt{4-l^2}/4$ by the same height argument using only separation and the lower angle bound. With $q=l^2\in[2,3]$, the sum $\sqrt{q-1}/2+\sqrt{q(4-q)}/4$ is concave, and is at least 1 at both endpoints. This proves the pair estimate.

For a star angle $\theta<\pi/3$ at $y$, if both adjacent radial lengths are below $\sqrt2$ in scaled units, the face is acute there and at both other angles (the squared radial lengths are below 2). Section 3 of the main argument gives an excess $A/r^2-A_0\ge c(\pi/3-\theta)$. This remains a lower bound with positive part for every such face since the excess is nonnegative.

Suppose $m\ge7$. The negative deviations at $y$ total at least $(m-6)\pi/3$. If no radial length is at least $\sqrt2$ in scaled units, this costs at least $2b(m-6)>0.018m$, impossible. Each long radial edge costs at least $2b$ on its pair of star faces. Two disjoint pairs exceed $12(0.018)$, so all pairs intersect. In a cycle of at least seven faces their union contains at most three faces. For $m=7$ a single pair already exceeds $7(0.018)$. For $m\ge8$ these at most three faces account for at most $\pi/2$ of the negative deviations. The pair and remaining faces together cost at least
$$
 2b+c\big((m-6)\pi/3-\pi/2\big)=(2m-13)b>0.018m .
$$
Thus $m\le6$.

## 2. All triangles are acute and every vertex has degree six

An angle at least $\pi/2$ has opposite side at least $\sqrt2$ in scaled units. If the neighboring pair includes a star face, the pair costs $2b$ in scaled excess, with at most $B_0$ uncharged for the one possible exterior face. This exceeds the budget since $2b>7(0.018)$. If both are exterior the edge is at least $\sqrt2$ in actual units and the actual excess is already at least $2b$. Thus every face is acute.

Use the one-face angular estimate from [Section 3](proof.md) in scaled units on the star and actual units outside. At any vertex of degree different from six, the incident faces have aggregate $D$ at least $\pi/3$. They would cost $2b$, again impossible. In particular $m=6$. This argument makes no assumption that the old lattice edges survived.

## 3. Short exterior edges from the new budget

Put $A_*=\sqrt{4r_0^2-1}/4$. Each star triangle has area at least $A_*$, by the minimum side triple $(r_0,r_0,1)$ and monotonicity inside the nonobtuse cone in squared lengths. In each use of this monotonicity the straight segment in squared lengths stays in the cone by convexity. Hence
$$
 d=\sum_{\rm exterior}(A-A_0)=6A_0-\sum_{\rm star}A
 \le 6(A_0-A_*)<0.070. \tag{2}
$$
Every edge of an exterior triangle is shorter than $L=23/20$. Indeed an edge of length at least $L$ has at least one exterior face. An exterior face incident to it costs at least $L\sqrt{4-L^2}/4-A_0$ above its baseline. A star face incident to this edge (it must be a rim edge) costs at least $L\sqrt{4r_0^2-L^2}/4-A_*$ above its baseline. Both comparison triples are acute. The two exterior charges, or one exterior and one star charge, exceed $0.070$ in either case. But all excesses over these baselines sum to $6(A_0-A_*)$.

## 4. The curvature of the boundary costs only quadratically

The six neighbors of $y$ form a simple strictly convex hexagon, since each interior angle is the sum of two acute star angles. Each rim vertex has four exterior faces. No exterior face touches three rim vertices, since a chord between nonconsecutive vertices runs through the interior. We can therefore use (2) of [the mesh argument](mesh.md), since $d$ is the area deficit of this hexagon.

We need the estimate $J(T)\le4.8(A_T-A_0)$ on exterior triangles. Fix their longest length $l\in[1,L]$. The area is at least $l\sqrt{4-l^2}/4$ and its excess at least $0.249(l-1)$ by the endpoint chord. At fixed $l$, $J^2$ is convex in the other two squared sides by its formula in the mesh argument. A maximum on $[1,l^2]^2$ is at a corner, giving for $J$ the three possibilities
$$
 \sqrt3\,l/2-\sqrt{1-l^2/4},\qquad
 \sqrt{l^2-1/4}-\sqrt3/2,\qquad 0 .
$$
The first is convex, zero at one and at most $1.19(L-1)$ at $L$. The second is concave and has derivative $2/\sqrt3$ at one. Thus $J\le1.19(l-1)$, which proves the estimate.

By (2) of the mesh argument and (2) here,
$$
 0\le d\le \frac{4.8^2}{\sqrt3}d^2,\qquad d<0.070 .
$$
This forces $d=0$. All exterior triangles are unit equilateral by the strict circumradius bound. The exterior is edge-connected and agrees with the lattice at infinity, hence every exterior vertex is a lattice point. Every original point is such a vertex, including the six neighbors of $y$. By the point count only one lattice point is missing. This contradiction proves the upper cutoff.
