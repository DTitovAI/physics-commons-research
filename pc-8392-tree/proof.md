# The tree conjecture for cyclic quadrilateral tilings

**Theorem (PC-8392).** In the edge-midpoint half-turn tiling of a nondegenerate convex cyclic quadrilateral, every nonsingular simple closed trajectory with relative index $-1$ has a tree as the part of the tiling skeleton in its bounded open interior. In particular it surrounds no tile.

The question is [Paris-Romaskevich, *Trees and flowers on a billiard table*, §11.1, Conjecture 3](https://arxiv.org/abs/1907.01178) and [*Tiling billiards and Dynnikov's helicoid*, §4.3, Conjecture 4.2](https://arxiv.org/abs/2102.10201). We use the folding picture of §2 of the latter paper. The argument below works directly with the graph of vertices on one side of a folded chord. It does not require a classification of singular trajectories.

## 1. A finite ordered graph lemma

Let a finite connected bipartite graph have two nonempty linearly ordered rows of vertices and $r$ active edge labels. Orient all edges from the first row to the second. Suppose that

1. each label is an increasing matching between a consecutive block in one row and a consecutive block in the other, and
2. in every closed walk, for each label separately, the number of forward traversals equals the number of backward traversals.

Then the graph is a tree.

**Proof.** Write $V,E$ for the vertex and edge counts. Make a graph $H$ whose vertices are the gaps between successive vertices within each row. Each pair of consecutive edges of a given matching joins the two gaps between their endpoints, with one gap in each row. Thus $H$ has $V-2$ vertices and $E-r$ edges. Include isolated gaps.

Consider real functions on the original vertices whose increment across a directed edge depends only on its label. Their space has dimension $1+r$. Indeed we can prescribe one base value and all $r$ increments arbitrarily, since the second hypothesis makes path integration independent of path. Every increment is recoverable because the label occurs.

Equivalently, prescribe the first value of each row and the consecutive differences within each row. An increment is constant along a matching exactly when the differences agree at the ends of every corresponding edge of $H$. No gap has been skipped, by the first hypothesis. If $H$ has $k$ components, the same dimension is $2+k$. Hence $k=r-1$, including the case of an empty gap graph. Its real cycle space has dimension
$$
(E-r)-(V-2)+k=E-V+1,
$$
the cycle dimension of the original graph.

There are two graph embeddings of $H$ into the original graph. Send every gap to its earlier endpoint, or every gap to its later endpoint. A pair of rows with a singleton causes no problem since that row supplies no gaps. A gap edge goes respectively to the earlier or later matching edge defining it. Each map is injective on vertices and edges, so on real circulations too. By dimension both maps on circulations are onto. Lift a nonzero circulation through the earlier map and project by the later map. This shifts every edge in its support up one rank in both rows, preserving coefficients. Iterating would exceed the last rank. Thus there is no nonzero circulation. $\square$

## 2. The two rows of the tiling

Use square-grid **indices**, independent of the shapes of the edges. For clarity, take a reference tile with cyclically ordered corners $0,P,Q,R$ indexed southwest, southeast, northeast, northwest. Put
$$
 u=(P+Q-R)/2,\qquad v=(R+Q-P)/2,\qquad w=(P+R-Q)/2.
$$
The vertex at $(i,j)$ is $iu+jv+\epsilon w$ with $\epsilon=(i+j)\bmod 2$. Even lower-left faces are translates of the reference tile and odd ones are translates of its half-turn. This realizes the specified edge gluings. Indeed neighboring faces exchange the shared endpoints by a half-turn. The two diagonal vectors $u+v=Q$ and $u-v=P-R$ are independent. The grid is locally finite and its four corner sectors at a vertex fit once around it (the four angles of the quadrilateral). Equivalently, the facewise map of the grid is a proper local homeomorphism of the plane, hence a homeomorphism.

Measure phases on the circumcircle in turns. Take the four positive successive circular gaps from the southwest corner to be $b,c,d,a$, with sum 1. Write $A$ for even vertices and $B$ for odd ones. Give edges the following phase increments modulo 1.

| Starting vertex | East | North | West | South |
|---|---:|---:|---:|---:|
| $A$ | $b$ | $-a$ | $d$ | $-c$ |
| $B$ | $-d$ | $c$ | $-b$ | $a$ |

The entries cancel on reversal. Around a face counterclockwise they are $b,c,d,a$ or $-d,-a,-b,-c$. Thus they integrate consistently modulo 1 on the grid. Putting each vertex on a circle of the original circumradius at this phase gives an isometry on each tile, with adjacent isometries agreeing on the shared edge and reversing relative orientation. This constructs the continuous fold $F$. In particular the table also applies to rational gaps, repeated phases and diameter edges.

## 3. Every finite component selected by an open arc is a tree

Take the induced grid graph on vertices with phase in an open arc of length $0<L<1$, using coordinates in $(0,L)$. Set $M=\max(a,b,c,d)$.

**Wide arc, $L>1-M$.** All components are infinite. Relabel the grid so that $a=M$ and $b\ge d$. One can turn the grid axes, reverse the phase coordinate if needed to keep the horizontal increments positive at $A$, and interchange east and west. These operations only permute the four gap sizes and preserve arc length. At an even vertex of coordinate $x$, use the following two steps.

* For $x\le c+d$, go east twice. The intermediate coordinate is $x+b\le c+d+b<L$ and the final coordinate is $x+b-d>0$.
* For $x>c+d$, go south, then east. The coordinates are $x-c$ and $x-c-d$, both in $(0,L)$.

Each pair increases the first grid index strictly. From an odd vertex of coordinate $y>d$ go east to $y-d$. For $y\le d$ go north to $y+c\le d+c<L$. Both reach an even vertex. This proves the assertion.

**Narrow arc, $L\le 1-M$.** Every edge with both ends in this arc realizes the displayed increment as an ordinary real difference. The other possible lift would have absolute value at least $1-M\ge L$, impossible in the open interval. Let $K$ be a finite component. A singleton is immediate. Orient edges from $A$ to $B$, labeling them by direction from $A$.

For a closed walk let $n_E,n_N,n_W,n_S$ be the signed label counts. Grid displacement gives $n_E=n_W$ and $n_N=n_S$. Alternation gives zero sum, so the counts in this order have the form $(z,-z,z,-z)$. The real phase change is
$$
 z(b+a+d+c)=z.
$$
It telescopes to zero. Hence every label balances, even if some increments coincide.

Order each parity row of $K$ by increasing coordinate, breaking ties lexicographically by the grid indices. For direction $e$ of increment $\delta$, an even vertex of $K$ has that edge in $K$ exactly when $0<x+\delta<L$. Indeed its neighbor then belongs to the same component. The analogous condition at an odd vertex is $0<y-\delta<L$. Both select consecutive blocks. The matching preserves order because it translates the real coordinate by $\delta$ and the indices by the same vector $e$ throughout. The lemma applies and proves the assertion.

## 4. The inner boundary walk

Let $\gamma$ be the trajectory and $U$ its bounded interior. Across an edge, refraction reverses the tangential component and folding reverses the normal component. The folded velocity therefore reverses, so $F(\gamma)$ lies in one line $\ell$. In each visited convex tile the entire chord cut out by this line is traversed. There is only one such chord there, so simplicity excludes a second visit, counting cyclically. Nonsingularity excludes a chord ending at a vertex or running along an edge.

In each visited tile the endpoints of the chord divide the tile boundary into two arcs. Choose the one on the interior side of $\gamma$. Its vertices all lie in $U$ and fold strictly to the same side of $\ell$. At an edge crossing, both consecutive chosen arcs use the same portion from the crossing to the endpoint in $U$. Thus their signs agree at that endpoint. Around the whole trajectory the chosen vertices belong to one open circular arc and are connected by the full edges of the chosen arcs, allowing an arc with just one vertex.

The selected component $K$ containing them lies in $U$. Indeed along an edge between two vertices on the same strict side, the folded image stays on that side, so the edge misses $\gamma$. Boundedness and local finiteness make $K$ finite, hence a tree by §3. This argument imposes no condition on other components of the preimage of $\ell$.

If a tile were wholly inside $U$, take a point in its interior. Replace each traversed chord by the chosen boundary arc. Each replacement is a homotopy inside its visited tile, avoiding the point. Cancel the immediately retraced portions at each crossing. This leaves a closed walk in $K$ with winding number $\pm1$ about the point. A walk in a tree contracts in that tree, a contradiction.

Finally, every tile meeting $U$ through its interior is visited, since an unvisited tile meeting $U$ would be wholly inside it. A boundary contact with the trajectory would itself force a visit by transversality and vertex avoidance. Thus the skeleton in $U$ consists of the connected inner boundary arcs with crossings omitted, including the edge portions ending just short of $\gamma$. It has no cycle since a simple edge cycle in $U$ would enclose a tile there by the Jordan theorem and the grid tiling. This proves both formulations. $\square$
