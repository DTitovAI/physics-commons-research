# Finite, volume-exact descent for polyhedral periodic foams

Denis Titov · Independent researcher · [OpenPhysics-Bench Problem 22](https://openrsi.foundation/openrsi-physics/#task-kelvin-foam)

Count shared area once. For $m$ equal cells of volume $V$ per period and interface area $A$ in the quotient, the mean normalized full cell area is $2A/(m V^{2/3})$.

**Theorem 1.** Let a lattice-periodic tiling of three-space have finitely many bounded polyhedral cells up to translation, each the closure of a connected open set with embedded polyhedral manifold boundary. Assume a conforming finite triangulation modulo the lattice and ordinary interfaces separating two different lifted cells. There is a strict area improvement through a finite polyhedral replacement. It has the following properties.

* the same lattice and number of cell orbits,
* exactly the same volume for each individual cell,
* arbitrarily small support volume modulo translations,
* rational new vertices if the input vertices and period vectors are rational.

The replacement may refine the mesh and change adjacencies. The assertion is for lifted cells, so two different translates of one quotient cell are allowed to meet. It does not assert strict descent if a triangle budget, grid denominator or incidence structure is fixed. No equal-volume assumption is needed in the proof.

The point is a construction within finite polyhedra. The classical Plateau laws already obstruct polyhedral optimality in broad variational settings. Here the two operations are given explicitly, including the case in which **all** open edges balance, and no smooth minimizing surface or limiting relaxation is used as a competitor. [Theorem 2](mesh.md) solves a restricted local optimization and gives one finite periodic mesh. Neither result claims to beat Weaire–Phelan.

## 1. Volume repair

In a flat interface reserve a triangle $abc$ in its relative interior. Cone its boundary to its centroid and displace the centroid by $w$. The signed transfer is exactly
$$
 \det(b-a,c-a,w)/6 .
$$
The area increase is $O(|w|^2)$ because the three triangular areas are smooth at the starting position and have zero total first derivative. Indeed for tangential displacements the sum is constant locally, and for normal displacements each derivative vanishes. A fixed transverse direction gives any sufficiently small prescribed signed volume. With rational data the direction and the displacement can both be rational.

For a change in a small ball about a point of the tiling, its incident lifted cells have a connected adjacency graph through the old sheets meeting that point. This follows by joining regular directions on a transverse circle or sphere by paths missing the lower-dimensional junctions. Reserve disjoint flat repair patches on edges of a spanning tree of that graph, outside the change and still close to the point. Eliminate the cell volume errors from the leaves inward. The last error vanishes by conservation. For errors of order $\epsilon$ the whole repair costs $O(\epsilon^2)$ in area. Use one neighborhood so small that lattice translates of its closure are disjoint. Every affected lifted cell gets zero net change from each such neighborhood. For rational polyhedra transfers are rational by oriented tetrahedral volumes. No implicit equation has to be solved for the correction heights.

## 2. Edge replacement

At an interior point of an edge ignore artificial coplanar subdivisions. In the plane normal to the edge let $t_j$ be the outgoing unit half-sheet directions in circular order. For two sheets that form a crease, or three not meeting at equal angles, $\sum t_j\ne0$. Move the middle point of a short common edge segment by $h v$ in the direction of this sum, keeping its two ends fixed. The transverse vector $v$ need only have positive dot product with the sum.

More explicitly, use axial endpoints $\pm H e$, where $e$ is the unit tangent, and on each panel take the outer line at $R_j t_j$ parallel to the segment. Triangulate the rectangle as a fan from the old midpoint to the outer three sides. Move the fan apex. The new area on that panel is
$$
 R_j\sqrt{H^2+h^2(v\cdot \nu_j)^2}+H|R_jt_j-hv| ,
$$
where $\nu_j$ is the unit normal to the panel. Hence the first variation is $-Hh\sum_j t_j\cdot v$ up to $O(h^2)$. The perturbed fan is embedded for small $h$. In each transverse slice the initial arms from the common shifted point remain parallel to the old ones, and the outer portions lie in disjoint narrow angular sectors about the respective arms as viewed from that point.

If there are at least four sheets, take two consecutive ones making an angle $\theta\le\pi/2$. Move only these two along an interior direction $v$ close to their bisector. Insert the triangle bounded by the old segment and the two new segments. Its area is $Hh|v|$. Thus the total change before repair is
$$
 Hh\big(|v|-(t_1+t_2)\cdot v\big)+O(h^2)<0,
$$
since $2\cos(\theta/2)\ge\sqrt2$. In each transverse slice the new arms lie in the selected sector. The segment connecting the two junctions separates the two adjoining outside chambers, which are distinct because a lifted cell has embedded manifold boundary. This describes the local partition even when the other sectors have very small angles. For an edge of any valence the changes have volume $O(h)$, so section 1 preserves the strict gain. Rational segment endpoints and outer lines are available by interpolation, and rational transverse directions are dense in a rational normal plane. One can halve rational $h$ until embedding and strict descent hold.

It remains to treat a foam whose only genuine edges have exactly three sheets at $120^\circ$.

## 3. The balanced case and its dual

Each lifted cell is convex. Here are details to avoid imposing this as an assumption. A generic plane section missing vertices and transverse to the edges has no reflex corners because each corner is a section of a convex dihedral wedge. Every component of the section of the open cell is therefore a convex polygonal domain, with no holes. For two interior points join them by a polygonal path in the open cell. Perturb the vertices slightly, including the endpoints if necessary, so every triple of path vertices spans a generic plane. There are only finitely many degeneracies to avoid. Two consecutive segments lie in one component of that section, and can be replaced by the chord, still in the open cell. Repeat using triples of the original perturbed vertices. Taking limits gives convexity of the closed cell.

Take an extreme vertex of a cell and center coordinates there. The tangent cones at the vertex give a complete fan. Integrate the unit normals across its sheets by assigning a vector $a_i$ to each incident chamber so that $a_j-a_i$ is the unit normal pointing from $i$ to $j$ on their common sheet. The increments sum to zero around every triple line. On the spherical link these elementary cycles generate all dual cycles, since the sphere is simply connected. This defines the $a_i$ up to a common translation.

The continuous piecewise linear function equal to $a_i\cdot x$ on chamber $i$ is convex. Along a generic segment its slope increases at each crossing, and the general case follows by continuity. Thus it equals $\max_i a_i\cdot x$. The regions are exactly its full-dimensional linearity cones, since adjacent gradients differ and a convex function has convex contact sets with each supporting plane. The hull of the $a_i$ is three-dimensional because one of the cones is pointed. It is a convex polytope with every edge of unit length and triangular facets since its normal fan is the given fan, and each ray is incident with three chambers. There are no coplanar subdivisions in its facets.

If the dual were a regular tetrahedron at every extreme vertex, every planar facet of a lifted cell would have all its interior angles equal to $\arccos(-1/3)$. Indeed the fan rays at a tetrahedral vertex are the regular tetrahedron's outward facet normals, and each sector angle is the angle between two of them. This angle lies strictly between the regular pentagon and regular hexagon interior angles, so no such polygon closes by the angle sum. Choose a vertex with nontetrahedral dual.

We use the classical classification of the eight convex deltahedra in [the distance check](distance.md) to establish that every nonedge has length strictly greater than a side. The chosen dual has at least one nonedge since a three-dimensional simplicial polytope with $v>4$ vertices has only $3v-6$ edges.

## 4. Opening a nonedge with a logarithmic cutoff

Choose a nonadjacent pair $i,j$ of the dual. Write $b_k=\ell a_k$ with common edge length $\ell>0$. Only the term for $i$ receives a nonnegative perturbation in the following maximum.
$$
 x\longmapsto\max_k \{ b_k\cdot x+\mathbf 1_{k=i}\,\tau(x)\}.
$$
Start with $\tau=1$. There is a patch of positive area between $i$ and $j$ in this new partition. Take a direction $w$ strictly inside the old $j$ cone and set $x=w/((b_j-b_i)\cdot w)$. At $x$ the two functions tie strictly above all others. A relative open disk in that plane still has this property. Fix a closed subpatch of area $A_0>0$. Let $r_0$ be large enough to contain it strictly inside the cube $|x|_\infty\le r_0$.

Set $\tau=1$ in this cube. On the $L$ shells
$$
 r_k\le |x|_\infty\le 2r_k,\qquad r_k=2^k r_0,\qquad 0\le k<L ,
$$
decrease $\tau$ by $1/L$ linearly in $|x|_\infty$ on each shell, then set it to zero. The new partition is polyhedral and agrees with the original outside a finite cube. Interfaces are cut by affine comparisons on the six pyramidal sectors of each shell.

For clarity about cell topology, on each ray in any old cone other than $i$ the old winner stays the same among the unraised functions. Only an initial segment can pass to $i$, by monotonicity of $\tau$ and linear growth of the old advantage. More explicitly in the interior of the old cone $k\ne i$ there is a unique positive crossing radius, varying continuously up to the cone boundary, with value $r_L=2^L r_0$ in the infinity norm at zero advantage. This follows from the strict decrease on the shells and constancy of $\tau$ in the core. Truncate the whole replacement in a slightly larger cube so every such outer region is a radial collar over a closed polygonal disk. The new $i$ cell includes the origin and retains all its old rays. Its new boundary inside the cube is a radial graph over the closed complement of the interior of the old $i$ polygon on the sphere, also a disk. Thus the replacement patches close along the old boundary curves without cutting off isolated pieces. Polyhedral patches can be triangulated conformingly, including their common refinements on the outer boundary.

Here is the area comparison. For a sheet between $k$ and $l$ orient its unit normal $\nu$ from $k$ to $l$. The sum of the fluxes
$$
 \int (b_l-b_k)\cdot\nu/\ell\,dA
$$
is unchanged by the operation. Apply the divergence theorem with a constant vector in each chamber and use identical data on the outer boundary. The old flux equals its interface area. The new area minus the old area is therefore the sum of integrals of
$$
 1-(b_l-b_k)\cdot\nu/\ell . \tag{1}
$$

For unchanged pairs the integrand vanishes. A moved interface is between $k$ and $i$ with unit normal parallel to $b_i-b_k+\nabla\tau$, pointing towards $i$. Write $d=|b_i-b_k|\ge\ell$. For $|\nabla\tau|\le\ell/2$, this unit normal differs from the original direction $(b_i-b_k)/d$ by at most $2|\nabla\tau|/d$. Thus (1) is at most
$$
 1-d/\ell+2|\nabla\tau|^2/(\ell d)\le 2|\nabla\tau|^2/\ell^2 .
$$
The same estimates hold almost everywhere on any sheet coincident with a shell boundary by taking the normal direction from either affine piece. In the core the particular $i,j$ patch alone contributes at most $-G$ where $G=A_0(|b_i-b_j|/\ell-1)>0$. Every other core contribution is nonpositive.

For $v$ incident chambers, in shell $k$ each moved interface in one pyramidal sector is a piece of a plane inside a ball of radius $2\sqrt3 r_k$. Counting all six sectors and the $v-1$ pairs gives an upper bound $72\pi(v-1)r_k^2$ on the area to charge. Since $|\nabla\tau|\le1/(Lr_k)$ there, the **total** area change is at most
$$
 -G+\frac{144\pi(v-1)}{\ell^2 L}.
$$
Choose finite $L$ so that this is strictly negative and the slope condition holds. With this profile fixed, shrink the entire operation by a homothety of ratio $\rho$ to fit the original vertex neighborhood. The gain is of order $\rho^2$, the individual volume errors are $O(\rho^3)$ and the repair costs only $O(\rho^6)$. Small positive $\rho$ works.

For rational input, take rational normal representatives on all the old interfaces. The ratio of the lengths of any two representatives at a triple line is rational since the absolute cosine is $1/2$, so the product of their lengths is rational, and their squared lengths are rational. Connectivity through triples propagates this to the entire link. Taking $\ell$ equal to the length of one representative and translating one $b_i$ to zero makes all $b_i$ rational. The affine comparisons, shell radii and scale can then be chosen rational. All plane cuts and volume repairs are rational operations. Strict area decrease can be certified by enclosing square roots of rational squared triangle areas. One may dovetail the precision and scale search, so equality at an unsuccessful trial cannot stall it.

This proves Theorem 1. The shell count is a finiteness bound, not a practical triangle budget. The following [explicit octahedral operation](mesh.md) needs only twenty radial intervals for the example computed there.
