# Equality in the invariant horoball packing bound in hyperbolic three-space

## 1. Statement

For [PC-14293](https://openrsi.foundation/openrsi-physics/commons/p/PC-014293/) I propose the following affirmative answer. In curvature $-1$, every isometry-invariant probability on packings by horoballs with coverage probability equal to the Böröczky–Florian simplex density is carried by a single periodic orbit. In fact the underlying **unmarked collections of horoballs** in all equality cases agree up to isometry almost surely. No ergodicity assumption is needed.

The question is motivated by Bowen, Michelen and Perkins [1, Question 64]. I use the invariant-law formulation in the problem. I do not infer global rigidity of arbitrary individual packings from an asymptotic density insensitive to local defects. The only fixed numerical input is the meaning of the simplex density, the fraction of a regular ideal tetrahedron covered by its four mutually tangent symmetric vertex horoballs. Its identification with the comparison constant below is included.

## 2. A truncated nearest-cell construction

A packing is locally finite in the sense that only finitely many horoballs meet any compact set. For each one meeting it, moving a unit distance from a point of intersection toward the ideal center gives the center of an interior ball of radius $1/2$, all disjoint and in a bounded neighborhood. The same reasoning handles horoballs at bounded distance from the compact set. Thus the collection is countable, and in a nonempty packing a nearest member exists at each point, using signed distance to the boundary, negative inside.

Fix a member $H$. In upper half-space coordinates $(x,z)\in\mathbb R^2\times(0,\infty)$ make it $z\ge1$. The remaining coordinates on the horosphere are unique up to Euclidean isometry. Every other member has a foot $p$ on the ideal plane and Euclidean diameter $a\le1$. Two such sites $(p,a),(q,b)$ satisfy
$$
 |p-q|^2\ge ab. \tag{1}
$$
This follows by subtracting the squared height difference from the squared sum of the Euclidean radii. There cannot be two distinct members with the same ideal center.

Signed distances to $H$ and to the site $(p,a)$ are $-\log z$ and $\log((|x-p|^2+z^2)/(az))$, respectively, by inversion centered at $p$. Thus the part of the nearest cell of $H$ with $z^2\ge c=2/3$ has equation
$$
 z^2\ge T(x)=\max\big(c,\ \sup_{(p,a)}(a-|x-p|^2)\big).
 \tag{2}
$$
It contains $H$. The truncated cells of different members have disjoint interiors up to null boundaries, since signed distance ties lie on bisectors. They need not exhaust space. Hyperbolic volume in a column per $dx$ equals $1/2$ for $H$ and $1/(2T(x))$ for (2).

Only sites with $a>c$ can affect this volume. These have feet separated by more than $c$ and only finitely many matter on each compact piece of the plane. Give each such site the part of its disk of radius $A=\sqrt{a-c}$ where it maximizes the score $a-|x-p|^2$. The interiors of these planar cells are disjoint. Boundaries are null. The leftover region has $T=c$. We will compare the mean of $1/T$ on each positive-area cell separately.

## 3. The planar inequality and all its equality conditions

Consider a site $(p,a)$ with $a>c$. A competitor $(q,b)$ with $b>c$ cuts the disk by a line perpendicular to the segment of length $D=|p-q|$. The permitted side contains $p$, and the distance from $p$ is
$$
 l=\frac{D^2+a-b}{2D}\ \ge\ \frac{ab+a-b}{2\sqrt{ab}}
 \ \ge\ \frac{2a-1}{2\sqrt a}.
 \tag{3}
$$
The expression increases with $D\ge\sqrt{ab}$ since $ab>a-b$ in this range. The middle expression decreases with $b$ at fixed $a\le1$. Furthermore
$$
 \frac{(2a-1)^2}{4a}-\frac34(a-2/3)=\frac{(a-1)^2}{4a}.
$$
Thus the center is strictly interior and each nontrivial cut removes a cap of angular half-width $\alpha=\arccos(l/A)\le\pi/6$. Equality in the angle bound forces $a=b=D=1$.

No three sites can have scores at least $c$ at the same point $x$ except for three unit sites in the regular limiting position. Indeed for each pair,
$$
 (p-x)\cdot(q-x)\le(a+b-2c-ab)/2\le-1/6,
 \qquad |p-x|,\ |q-x|\le 1/\sqrt3 .
$$
The three directions would have pairwise angular distances at least $120$ degrees. They must be equally spaced, with every length maximal and every pair at distance one. In particular no score can exceed $c$ at a triple intersection. The open arcs cut off on the boundary circle of the site disk therefore cannot overlap, since each cutting competitor has score strictly above $c$ on its open arc.

It follows that the cell decomposes into triangles from $p$ to the cutting chords and circular sectors of radius $A$ in all remaining directions. Indeed a radial ray meets a removed cap only when its boundary point is on that arc. This also shows that no further line shortens one of the triangles. Only finitely many cuts are involved.

On a triangle use angle $\psi$ from the chord normal. Its outer radius is $l/\cos\psi$. Under uniform area, the variables $u=\tan\psi/\tan\alpha$ and $w$ equal to the squared radial fraction are independent uniform on $[-1,1]$ and $[0,1]$ respectively, since the angular weight is proportional to $\sec^2\psi$. Thus
$$
 T=a-(a-c) w(\cos^2\alpha+u^2\sin^2\alpha).
$$
On a circular sector the expression in parentheses is replaced by one. For fixed $u,w$, this $T$ is nondecreasing in $a$ and in $\alpha$ for $0\le\alpha\le\pi/6$. Its maximum occurs at $a=1,\alpha=\pi/6$. Hence in each planar cell
$$
 \operatorname{mean}(1/T)\ \ge\
 C=\int_0^1\int_0^1\frac{du\,dw}{1-w(3+u^2)/12}.
 \tag{4}
$$
Both comparisons are strict in mean if the parameter differs from its maximizing value. Every circular sector of positive area gives strict inequality, as does every positive-area part of the leftover region since $1/c>C$. Equality on a site cell requires $a=1$ and six arcs of width $\pi/3$ exhausting the circle. Thus it is a regular hexagon with six unit competitors at distance one in equally spaced directions. Conversely these data give equality.

## 4. Calibration of the constant

Take the ideal tetrahedron with vertices infinity and the vertices of a unit equilateral triangle in the ideal plane. It is regular. Use $H$ as above and the three unit-diameter horoballs at those vertices. The four are mutually tangent. They are permuted by the tetrahedral symmetries since mutual tangency fixes the decoration (with the four vertices fixed the three finite diameters have pairwise products one, and then the top height is one).

Above the triangle, the face opposite infinity has squared height at most $1/3$ by its circumradius. The closest planar vertex is at distance at most $1/\sqrt3$. Thus the part of the tetrahedron nearest to $H$ starts at squared height $1-\min_p|x-p|^2\ge 2/3$. Splitting the base by the three vertex regions and bisecting each gives six half-triangles of the chord calculation with $\alpha=\pi/6$ (the chord normal runs to an edge midpoint and the outer corner is the circumcenter). Reflection restores the same mean on each half. The volume of this nearest part divided by the volume occupied there by $H$ is $C$. The four nearest parts are congruent and the occupied parts belong to their own nearest parts. Consequently $1/C$ is exactly the simplex density $\delta_{\rm BF}$, approximately $0.853276$.

## 5. Invariant density and absence of defective cells

Here is a volume transport that avoids taking averages over larger and larger disks on a selected horosphere. In the planar decomposition at each $H$, subdivide the leftover into intersections with unit squares of an auxiliary grid. Ignore pieces of zero area. Use a uniformly rotated grid translated uniformly modulo its lattice, and average the transport below over this grid. Its distribution is unchanged by any planar isometry. A separate average for each member suffices, without any simultaneous choice of frames.

For a planar piece $P$ let $A_P$ be its vertical region in $H$ and $B_P$ its vertical region in (2). Both have positive finite volume and
$$
 \mathrm{vol}(B_P)\ge C\,\mathrm{vol}(A_P).
$$
Send from each unit of volume of $A_P$ mass $C$, uniformly spread throughout $B_P$. In other words the transport has density in the two volume variables $(v,w)$ given by the sum over members and pieces, averaged over grids, of
$$
 C\,{\bf1}_{A_P}(v){\bf1}_{B_P}(w)/\mathrm{vol}(B_P).
$$
One may omit ties everywhere. All constructions are measurable by local finiteness, comparison of scores and integration. In more detail, members can be enumerated using countably many rational test balls interior to them, with repeats removed, and frames chosen measurably in fixed ambient coordinates. The grid average makes the result independent of those choices. Null boundaries cause no contribution by Tonelli.

The expected density of this transport is invariant under simultaneous isometries of $v,w$, and hence symmetric, since an isometry interchanges any two points. The expected outgoing and incoming masses per unit volume agree by integration. Outgoing mass is $C$ on the covered set almost everywhere, zero elsewhere. Incoming mass is at most one almost everywhere because the truncated cells do not overlap in positive volume. This proves $C\delta\le1$ for coverage probability $\delta$. Equivalently all these per-unit-volume statements can be integrated over a fixed bounded test ball and divided by its volume.

At equality the incoming mass must be one almost everywhere almost surely, first on each test ball and then on all space by countable exhaustion. A strict site inequality gives a strict deficit throughout a positive-volume region, unaffected by the grid. A positive-area leftover gives the strict incoming value $Cc<1$ on its truncated columns almost everywhere, also after grid averaging. An empty packing gives zero. Thus almost surely the packing is nonempty and **every** member has zero-area leftover and only equality site cells. This step excludes defects even if they would have zero density in an informal large-window count.

## 6. Propagation and periodicity

Fix any such realization. For every member normalized as $H$, there is at least one site above the cutoff, since the leftover is null. Every site above the cutoff has positive-area cell by (3), so all such sites have diameter one. These are exactly the members tangent to $H$. Each has six nearest neighbors on that plane, a unit apart, in directions spaced by $\pi/3$. Starting from two adjacent sites, the directions at either site are fixed as an unordered set by the edge between them. Propagation along the six steps therefore forces the full unit triangular lattice. No further unit site fits by the lattice covering radius $1/\sqrt3$. In particular the tangent members of $H$ are determined once two of them tangent to each other are known, with no orientation choice left over.

Consider the graph joining tangent horoballs. One connected component already comes within distance $\tfrac12\log(3/2)$ of every point of hyperbolic space. Indeed choose a nearest member **within the component** by local finiteness. Normalize it to be $H$. Its triangular lattice of tangent sites lies in the same component. Nearest comparison with them forces $z^2\ge2/3$, so the claimed bound follows. A horoball outside the component would contain points at arbitrarily large depth from its boundary, hence arbitrarily far from all members of this component. The graph is therefore connected.

Any ordered triple of mutually tangent horoballs is isometric to any other, by normalizing the first and matching the ordered unit edge on the plane. When two realizations share one such triple they share the entire star of the first member. For every neighbor in that star there is another neighbor tangent to it and to the first member. Thus the stars match across each edge, and by connectedness the realizations coincide. This proves the orbit assertion. Within one realization, the same argument shows that an isometry matching ordered triples preserves the whole packing. In particular the stabilizer acts transitively on members.

For discreteness, an isometry near the identity preserving the packing must fix each member in a chosen tangent triple, by taking interior test points and using disjoint interiors. The pointwise stabilizer of the ordered triple in the sense of fixing its three members is finite, since after normalization it acts by planar isometries fixing two distinct feet. For finite covolume, the planar lattice translations preserve the entire packing by the matching-triple argument. Every point can be moved so that a nearest member is $H$, then translated into a fixed planar fundamental parallelogram. The resulting column has $z\ge\sqrt{2/3}$ and finite volume. This gives finite quotient volume, equivalently finite Haar covolume since the point stabilizer of hyperbolic space is compact. Thus the stabilizer is a lattice as required.

## 7. Interpretation and sources

- [Bowen, Michelen and Perkins, A phase transition for the hard sphere model on the hyperbolic plane](https://arxiv.org/abs/2607.23873), §8.1, especially Question 64 and the adjacent observation about nonuniqueness. The result here concerns the invariant-law question only. There is no assertion of continuity from finite radii.
- [Kozma and Szirmai, Optimally Dense Packings for Fully Asymptotic Coxeter Tilings by Horoballs of Different Types](https://arxiv.org/abs/1007.0722), §§4 and 6. They report distinct optimal arrangements relative to prescribed tilings. The argument above predicts congruence of the bare collections for periodic realizations attaining the stated density, even when the aligning isometry does not carry the accompanying tiling or vertex types along. In particular, if the distinctness language is read as noncongruence even after forgetting all auxiliary structure, this is a point of tension for independent review. The tests are the actual unit tangencies in a normalized star and then propagation across triples.
- [Kozma and Szirmai, Optimal horoball packing densities for Koszul-type tilings in hyperbolic 3-space](https://doi.org/10.1007/s10474-026-01581-3), abstract. Multiple realizing tilings do not by themselves distinguish unmarked orbits.
- [Fejes Tóth, Fejes Tóth and Kuperberg, Ball packings in hyperbolic space](https://arxiv.org/abs/2202.10797), for density background.

The comparison in Sections 2–5 works before assuming any Coxeter symmetry or any regularity of a Delaunay decomposition.

### Local check on the two-size tetrahedral example

The endpoint pictured in [Kozma and Szirmai, Theorem 4.7](https://arxiv.org/abs/1007.0722) is a useful test of the distinction. In the reflection construction with the large horoball at infinity tangent to the opposite face, normalize its height to one. The opposite face is a hemisphere of radius one. The three small horoballs tangent to the top have diameter one, but their feet are an equilateral triangle of side $\sqrt3$, so the three small horoballs do not touch each other. Considering only those three feet would give an incorrect tangency test.

The vertical face reflections tile the plane by these triangles. Reflection of the top across the hemisphere in each triangle gives another horoball of diameter one, with foot at the triangle center. Indeed inversion in the unit sphere takes the plane at height one to a sphere through the foot with highest point at height one. The old vertices and the two classes of triangle centers form the unit triangular lattice. In unit lattice coordinates with bases meeting at $60$ degrees, the old lattice is generated by $(1,1),(-1,2)$, of index three, and the other two classes are its translates by $(0,1),(0,2)$. Thus the local star agrees with the equality test. The global argument above does not need to enumerate realizations or assume a reflection construction.
