# Two exact eight-cell witnesses

The competing volumes are constrained separately, not just in the mean. The following constructions share an interface complex at two resolutions. They are independent builds in the classical Weaire–Phelan topology. The optimization is numerical. The two final certificates are finite integer objects.

## Building the surfaces

Use the cube of side two with opposite faces identified. Begin with the origin and the body center. On the three cyclic copies of a line of the form $(t,0,1)$ put the two centers at the midpoints of the two successive unit intervals. This gives three chains of spacing one and eight sites per period in all. Construct the Voronoi diagram with the neighboring 26 periods and take one of each pair of interfaces incident to the central box. The construction gives two twelve-faced cells and six fourteen-faced cells. Cone every polygon to its vertex average, orient toward the neighboring site, and store corners modulo translations. Every split of a triangle at the three edge midpoints makes four new triangles. The two sides of each sheet use the same points.

Relax **all** points, including the junctions, by limited-memory quasi-Newton minimization of total single-counted area plus
$$
 \sum_i \lambda_i(V_i-1)+\frac32\sum_i(V_i-1)^2 .
$$
For an oriented triangle $a,b,c$ define $n=(b-a)\times(c-a)$. Its area gradient at $a$ is $(b-c)\times n/(2|n|)$. In the gradient of a whole cell volume it contributes $n/6$ at each corner, by the linear normal displacement formula, or by summing signed tetrahedra and canceling edges. The other cell has the opposite sign. The sum of cell volumes is invariant under shared changes of coordinates. With $D$ the first seven rows of the volume Jacobian, apply successive corrections $-D^t(DD^t)^{-1}(V-1)_{1:7}$ to remove the visible errors after each relaxation. The eighth volume follows by conservation.

Long coarse minimizations made some triangles almost collapse. The retained procedure uses early refinement, with respective budgets of 10, 18, 45 and 90 iterations for the four resolutions. The code [relax.py](relax.py) contains the complete initial price vector and update. This step is only a search. It is unnecessary to assume positivity of every intermediate mesh, convergence to a stationary point, or preservation of the eighth volume under floating-point arithmetic.

## Exact integer volume transfer

Round the point coordinates after scaling by $S=2^{27}$, with period vectors $2S$ times the coordinate axes. The target signed six-volume of each cell is $6S^3$. For an interior vertex $v$ of an interface shared by $i,j$, let
$$
 d_v=\sum_{(v,b,c)\in i} b\times c,
$$
where triangles are cyclically ordered with $v$ first in the lift of cell $i$. Moving every image of this vertex by an integer vector $w$ changes the six-volume by exactly $d_v\cdot w$ and that of $j$ by its negative. This is linearity of the determinant, with translation independence following by cancellation of consecutive neighbors around the link. The formula applies here with one occurrence of a vertex per triangle. A set with no shared triangles therefore has exactly additive transfers.

Use tree edges $(1,2)$ followed by $(i,0)$ for $2\le i\le7$, with cells numbered from zero. At each stage take separated vertices incident to just the two cells. Flatten the vectors $d_v$ into a row $d$ and let $\delta$ be the current discrepancy for the leaf. We need $d z=\delta$ over the integers, with small entries. For the two examples each edge uses six vertices and the gcd of the 18 entries is one. Apply lattice basis reduction to the rows
$$
 (e_i,0,M d_i),\qquad (0,U,-M\delta),\qquad M=2^{55},\quad U=2^{19}.
$$
A row ending in $(\pm U,0)$ gives the desired transfer after a possible sign change. This search is heuristic. [integer.py](integer.py) checks the exact identity, both changed six-volumes after each transfer and all eight final six-volumes, using unbounded integers. In both examples the largest single coordinate correction is **six integer units**. Thus rounding plus correction moves any coordinate by at most $6.5/2^{27}$ in the original units. The validity of the final embedded surface is checked separately.

## Results

* [Main witness](submission/foam.json), 35,328 cell-triangles, 8,472 periodic vertices. The normalized mean full area lies strictly between **5.28837188342948 and 5.28837188342949**.
* [Smaller witness](compact/foam.json), 8,832 cell-triangles, 2,032 periodic vertices. The corresponding interval is **5.28847128554056 to 5.28847128554057**.

The standalone verifier gave L2 for both. Its records at matching counts report approximately 5.2883748 and 5.2884818. These small differences are comparisons at fixed mesh counts only. The benchmark itself describes a finer discretization with lower area. Neither witness passes 5.28833. No optimality at a fixed count is asserted.

[area.py](area.py) checks the integer volumes and oriented face pairs, brackets each doubled triangle area using integer square roots at scale $10^{23}$, and divides their sum by $16S^2$. It does not implement the embedding tests. The full local checker outputs are [here](check_output.txt) and [here](compact_output.txt).

## A general precision statement

For a finite embedded periodic triangulated tiling by connected lifted cells, with equal volumes and nonsingular lattice, the exact rational equal-volume tilings are dense if one permits at most $m-1$ new periodic vertices and $4(m-1)$ extra cell-triangles, where $m$ is the number of cell orbits. This is an existence statement with unrestricted denominator. In particular the same infimum of area holds over real and rational meshes with unrestricted refinement in this class.

Indeed, choose a spanning tree of the adjacency graph on cell orbits (a general-position path proves connectivity). Subdivide the interior of one triangle per tree edge by inserting its centroid on both copies. Approximate the original period vectors and orbit representatives by nearby rational vectors, keeping the integral shifts. Embeddedness persists for sufficiently small perturbations. To see this, extend the periodic triangulation to a finite triangulation of the quotient including the cell interiors, with additional vertices as needed. Such an extension can be obtained by a common hyperplane subdivision followed by coning convex pieces, retaining the original marked faces as unions of triangles. For a subdivided face or edge use the original barycentric coordinates for all auxiliary vertices. After identifying the nearby lattices by a linear map, the piecewise affine displacement on this fixed refinement is periodic and its Lipschitz constant goes to zero, so the map stays a homeomorphism. For inserted centroids choose the initial refinement to respect the three subtriangles. This argument uses auxiliary vertices only for proving embedding, never in the output.

The new target is the rational box volume divided by $m$. At each leaf move the corresponding centroid along one coordinate direction with nonzero normal component. Section 1 of [the local proof](proof.md) gives an exact rational move, tending to zero with the initial perturbation. These vertices are on different triangles. The root is correct by conservation, embeddedness still holds and areas converge by continuity. Each insertion replaces two copies of one triangle with two copies of three, giving the count. Finally clear denominators. This lemma does not promise the coordinate cap of a particular checker. In the two witnesses the integer procedure above works within the existing meshes.
