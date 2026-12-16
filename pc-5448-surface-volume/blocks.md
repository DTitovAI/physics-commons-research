# From many arms to a volume estimate

Continuation of [the statement and coupling](proof.md). All decisions for a block use the same fields, meshes and marks as for adjoining blocks.

## 4. An interface lemma

Let $D$ be a finite rectangular array of tiles, with nearest-neighbour (face) edges. Each tile carries red, blue or both. Suppose that there is a face-connected red track and a face-connected blue track, each of coordinate diameter at least $m$ in tile units. A contact means either both colours in a tile or opposite colours across a face.

**Lemma.** If every side of $D$ has more than $m+1$ tiles and $d\ge2$, there is a star-connected set of at least $m$ tiles each incident with a contact.

Use the two-layer rectangular graph $D\times\{0,1\}$. Put red on the bottom wherever allowed and blue on the top wherever allowed, using the sole allowed colour on both copies otherwise. Lift the two tracks to their respective layers. Delete a minimal subset of bichromatic edges separating these two connected tracks. This is possible because deletion of all such edges separates them. Both sides of a minimal cut are connected. Indeed restoring any one cut edge must connect the tracks, so it joins their respective components and no other component is possible.

The cut edges form one connected family under the relation of lying on a common elementary square. To see this, every elementary square meets the cut evenly. If the family had two parts with no square between them, either part alone would meet every square evenly. Such a set of edges is a cut, as path parity from a fixed vertex is well defined. The squares generate all cycles in a rectangular grid, by commuting adjacent steps in different coordinates and cancelling inverse steps. A nonempty proper subcut is impossible since both sides of the original cut are connected. Project the cut endpoints to $D$. They form a star-connected set of tiles incident with contacts. If it had fewer than $m$ tiles, its coordinate bounding rectangle would have every span less than $m$. The complement of this rectangle in $D$ is face connected: it is a union of coordinate end slabs, at least one in each direction, and slabs in different directions intersect. Each track has a point outside the rectangle. Their lifts can be connected outside the projected cut, a contradiction.

## 5. One block

Use the disjoint interiors of translates by $L\mathbb Z^d$ of a core $B_{L/2}$. In this section centre a block at zero and use concentric boxes. All faces are aligned with the tile mesh. Subdivide space further into closed pixels of side $L^{-1}$ in a fixed aligned grid. Keep exactly the pixels on which $G_L\ge-s$ everywhere, adjoining pixels whose closures touch. A pixel path is a path in this finite graph when restricted to a box. Its union is path connected. We use only pixels contained in the box in question.

In $B_{4L}$ call the connected components of the kept pixels that meet its boundary **arms**. The designation always refers to the original kept pixels, even after some arms have been connected by new paths. Count as mass in the core the kept core pixels that have a pixel path in $B_{6L}$ to $\partial B_{6L}$, times the pixel volume.

The following properties of the base noise have joint probability tending to one.

1. Every tile of $B_{3L}$ meets an arm.
2. The mass in the core is at least $(\theta(t)-\epsilon/4)L^d$.
3. The connected-set cost conclusion of Section 3 holds in $B_{3L}$.

For the first two properties compare to $G$ at $v$. With probability tending to one, the supremum of $|G-G_L|$ on $B_{7L}$ is less than $(s-v)/3$, and the oscillation of $G$ on each pixel there is less than $(s-v)/3$. Use the tail and derivative versions of (6), a union bound over unit cubes, and pixel diameter $\sqrt d/L$. Thus all pixels meeting the unbounded component at $v$ are kept there. A path in this component from an interior point out of a mesh box gives a kept pixel path up to its first exit. Indeed the finitely many pixels intersecting the path up to the boundary give a connected cover, or one takes the closure from inside at the exit. For property 1 use (2) on concentric boxes of radius $h/4$ in all the tiles. The failure bound $C n^d\exp(-c h^{d-1})$ vanishes since $d\ge3$. Property 2 follows from the volume convergence in Section 1. Boundary faces have zero volume. These comparisons establish probabilities only. The three properties themselves are defined using local base data.

We connect all arms meeting $B_{2L}$. Initially keep each arm as its own class. In round $j$ merge classes using paths of the unit cubes declared open in that round inside $B_{4L}$, with the original arms and any previous connections retained. This rule can be implemented entirely by intersections of finitely many closed cubes. Every connection is contained in $\{U_L\ge-t+b\}$. Set
$$
 D_j=B_{h(3n-\lfloor jn/k\rfloor)},\qquad 0\le j\le k.
$$
Let $u_j$ be the number of classes after round $j$ containing an original arm meeting $D_j$. We claim that, with probability tending to one,
$$
 u_j\le\max(1,u_{j-1}/2)\qquad(1\le j\le k). \tag{7}
$$

Condition on the base data with properties 1–3 and all rounds before $j$. If at most one old class has an arm meeting $D_j$ the claim is immediate. Otherwise choose any such class, colour its original arms red and all other arms blue. Mark every tile of $D_{j-1}$ with every colour it meets. Property 1 supplies a colour everywhere. For each colour a path from $D_j$ to $\partial B_{4L}$ in one original arm gives a track up to the first exit from $D_{j-1}$. The tiles it touches within that box are face connected, since at any point where several closed tiles meet the incident tiles form a face-connected array. Each track has diameter at least $m=\lfloor n/k\rfloor-2$ in tile units.

By the lemma and property 3, at least $m/2$ incident tiles are not costly, for $n$ large. Select at least $c_d m$ of these with disjoint enlarged interiors. For each, choose opposite arm points giving its contact. Their unit cubes can be joined by one of the paths used in Section 3, choosing end cubes on the appropriate side of a mesh face. Those paths stay inside $B_{4L}$. Each success connects the chosen class to another class counted by $u_{j-1}$. Conditional on the past, the paths use disjoint fresh marks. By (5) their individual success probabilities are at least
$$
 p_n=\exp(-C_d h\log k-C A h)=n^{-o(1)}.
$$
Hence the probability that this class has no such connection is at most $\exp(-c_d m p_n)$. A union bound over at most $(8L^2)^d$ arms and $k$ rounds tends to zero. There is no union bound over partitions. When at least two old classes reach $D_j$, every new class counted at $j$ then contains at least two old classes counted at $j-1$. The partners need only reach $D_{j-1}$. This proves (7). Since $2^k>(8L^2)^d$ for large $L$, the desired merger follows.

Call the block locally successful if it has the required mass and all arms meeting $B_{2L}$ are connected by the above rule. Its failure probability tends to zero. Local success only uses noise and marks within $B_{9L}$, including allowances for the constants of cut unit cubes. Call it good if in addition
$$
 \sup_{B_{4L}} |U-U_L|\le b .
$$
Every good block has its counted mass in a single connected set of the target excursion. Two face-adjacent good blocks share a connection. In fact, take any counted pixel of the first and its path up to the boundary of its $6L$ box. The pixel lies inside both $2L$ boxes. The path reaches the boundary of each $4L$ box since their centres are distance $L$ apart. Restrict to the two initial portions separately. This gives the same starting pixel in arms merged in each block. Consequently every block in an infinite face cluster of good blocks contributes at least its counted mass to the actual unbounded component.

## 6. A uniform joint bound

Given any $p>0$, for one sufficiently large **fixed** $L$ and every finite collection $S$ of block indices,
$$
 \mathbb P(\text{all blocks of }S\text{ are bad})\le p^{|S|}. \tag{8}
$$
First separate indices by at least 24 in sup norm. Their local failures are independent with probability $\eta_L\to0$. For any $j$ of them to have tail failures, select one distinct unit cube from each $4L$ box. By the tail variant of (6) and a union bound the probability is at most
$$
 [C L^d\exp(C-c b^2 e^{c_0 L^2})]^j=\zeta_L^j .
$$
For any prescribed split into local and tail failures, Cauchy–Schwarz gives a bound $\eta_L^{i/2}\zeta_L^{j/2}$ where $i+j$ is the number of separated indices. Sum the splits. For arbitrary $S$, take a largest residue class modulo 24 in each coordinate, retaining at least $|S|/24^d$. This proves (8). Independence between local events and tails was never required.

## 7. Counting the volume lost in holes

Here work on the block lattice. We supply the argument because an exponential bound for the radius of a finite component alone would not give (1). For a finite star-connected set $A$, let $H(A)$ consist of $A$ and all finite face components of its complement. This fill lies in its coordinate bounding box and satisfies
$$
 |H(A)|\le C_d |A|^{d/(d-1)}. \tag{9}
$$
Indeed its external edge boundary has at most $2d|A|$ edges, since an edge to the unbounded complement starts in $A$. Use the lattice edge isoperimetric inequality, or apply Loomis–Whitney to the coordinate projections, which each have size at most the number of boundary edges.

All star clusters of bad vertices are finite almost surely for $p$ small, by (8) and the walk count. Every site outside the infinite good face clusters belongs to the fill of a bad star cluster. For a finite good face cluster $K$, fill its finite complementary holes and take the edges from this fill to the unbounded complement. The fill and its exterior are connected, so the square parity argument of Section 4 on $\mathbb Z^d$ makes the exterior endpoints star connected. They are bad, as the inner endpoints belong to $K$. Every path from $K$ to infinity meets those bad sites. Bad vertices themselves need no argument.

Let $\Lambda$ be a lattice box of side $r$ in numbers of sites. For fixed $\eta>0$ we show that the probability at least $\eta r^d$ sites in $\Lambda$ are outside infinite good clusters is at most $\exp(-c r^{d-1})$ for $p$ small. There are at most $(r+2s+2)^d C_d^s$ possible sets $A$ of size $s$ with $H(A)$ meeting $\Lambda$: there must be a vertex within distance $s$ of the box. The chance of any such bad cluster with $s>r^{d-1}$ is already at most $\exp(-c r^{d-1})$ by (8).

For smaller clusters put $V_A=|H(A)\cap\Lambda|$, let $I_A$ indicate that $A$ is a whole bad star cluster, and write $X=\sum_A V_A I_A$ over the small sets. Expand the finite product of $1+(e^{V_A/r}-1)I_A$. Distinct clusters that occur together have disjoint vertex sets, so each joint probability is bounded by the product of $p^{|A|}$ by (8), and is zero for overlapping distinct sets. Thus
$$
 \log\mathbb E e^{X/r}\le \sum_A p^{|A|}(e^{V_A/r}-1)
 \le C_d r^{d-1}\sum_{s\ge1}(1+s)^d s^{d/(d-1)}(C_d e^{C_d}p)^s .
$$
Here $V_A/r\le C_d s$ by (9) and $s\le r^{d-1}$. Choose $p$ so the last expression is at most $\eta r^{d-1}/2$, then apply Markov's inequality. Overlapping fills only overcount the lost volume.

Finally choose $\eta=\epsilon/4$ and fix $L$ as above. Take the centred lattice box of cores wholly inside $B_R$, of side $r\sim 2R/L$. Its volume fraction is at least $1-\epsilon/4$ for all sufficiently large real $R$. Outside the exceptional event just estimated, the target volume fraction is at least
$$
 (1-\epsilon/4)^2(\theta(t)-\epsilon/4)>\theta(t)-\epsilon.
$$
Together with Section 1 and symmetry this proves (1).
