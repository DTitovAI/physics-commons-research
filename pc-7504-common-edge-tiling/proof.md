# Dense IDS jumps in one linearly repetitive tiling under whole-side adjacency only (partial result)

## Statement and conventions

A restricted graph model. Two tiles are neighbours only when the same segment is an entire polygon side of each tile. This is an extra hypothesis. The usual positive-length contact question remains open. We use geometric van Hove windows and normalize the density of states per tile. We make no assertion that this extra convention is required by [1].

**Partial theorem (common entire side of both polygons required).** There exists a single linearly repetitive tiling of the plane by a finite list of convex polygons up to translation, with a connected common-edge graph of maximum degree four, such that the density of states measure satisfies

$$
\nu\ \ge\ \sum_{k\ge0}\frac{3}{68\,4^k}
\sum_{\ell=1}^{m_k}\delta_{4-2\cos(\pi\ell/(m_k+1))},
\qquad m_k=4\cdot 2^k-2. \tag{1}
$$

In particular the jumps are dense in $[2,6]$ and the atomic mass is at least $4/17$. No finite bound on the number can apply to this tiling. This leaves open the stronger restriction to face-to-face tilings, and the different graph convention of counting every positive-length overlap.

## 1. Marked strips

Put $v(j)=v_2(3j+1)$ for every integer $j$, where $v_2$ counts factors of two. The argument never vanishes. Mark position $(i,j)$ when $v(i)\ge v(j)$. For a fixed row $j$ with $k=v(j)$, the marked columns are exactly one residue class modulo $2^k$ because $3$ is odd. Such rows have frequency $2^{-k-1}$, since they form one class modulo $2^{k+1}$.

The main strip in row $j$ has midline $y=3j$ and half-height one. In the following description use coordinates relative to this midline. At every marked column put a hub centered at $X=8i$. Consecutive centers have separation $L=8\cdot 2^k$. The hub consists of three tiles, in coordinates relative to its center:

* the square $[-1,1]^2$,
* the pentagon with vertices $(1,-1),(2,-1),(5/2,0),(2,1),(1,1)$ in that order,
* its reflection across the vertical axis.

Between consecutive hubs, translate the left center to zero. Split the upper rim from $2$ to $L-2$ into $m=L/2-2$ intervals of length two. Write $a_i=2+2i$ for their endpoints, $0\le i\le m$. On the midline use $b_i=a_i$ except $b_0=5/2$ and $b_m=L-5/2$. For $1\le i\le m$ draw the upper tile in column $i$ with vertices

$$
(b_{i-1},0),\quad (b_i,0),\quad (a_i,1),\quad (a_{i-1},1).
$$

Reflect in the midline to get the lower tile. Even the shortest interval has $m=2$, so the end tiles do not interfere. These trapezoids or rectangles are convex. Their vertical seams, two end slopes and midline segments partition the region between the two facing pentagons with no gaps or interior overlap. We call these pairs of tiles the rails.

In the intervening band $3j+1\le y\le 3j+2$ put the rectangles with horizontal intervals $[2h-1,2h+1]$ for all integers $h$. Call this row the belt. This completes the plane tiling. All positions lie on a half-unit grid, with finitely many shapes and uniformly bounded diameters.

## 2. Graph and eigenfunctions

Within a belt consecutive rectangles share vertical sides. Each central square joins the belts above and below on its full horizontal sides, and both pentagons on its vertical sides. A pentagon joins the first or last pair of rail tiles on its two slopes. Its short horizontal sides have no equal belt side. Along the rails the outer horizontal sides have even endpoints and the belt sides have odd endpoints. Each overlap there has length one, with both sides of length two. It creates no common edge.

Thus each rail tile has degree three, with its reflected partner and a neighbor on either side, counting a pentagon at an end. There are no other rail incidences. All vertices connect to a belt, and the hubs in each row connect the belts on its two sides. This proves connectedness. Counting the stated edges gives maximum degree four.

In just one interval put values $u_i$ above and $-u_i$ below. Use zero on all other tiles and write $u_0=u_{m+1}=0$. At either pentagon the two contributions cancel. Every other zero tile has only zero neighbors apart from possible zero entries on the rails themselves, where we use the full rail equation. On the upper row the combinatorial Laplacian gives

$$
3u_i-(-u_i)-u_{i-1}-u_{i+1}=4u_i-u_{i-1}-u_{i+1}.
$$

The lower row gives the negative. Consequently $u_i=\sin(\pi\ell i/(m+1))$ gives the energies in (1). Distinct intervals have disjoint active tiles. Within an interval the $m$ sine vectors are orthogonal by symmetry of the tridiagonal matrix and distinct eigenvalues. This also counts multiplicities when energies repeat across scales.

**Failure with the usual contact rule.** For any one of the modes above, the zero belt tile over $[1,3]$ sees only one tile with a nonzero value, via $[2,3]$. Its Laplacian becomes $-\sin(\pi\ell/(m+1))\ne0$ for every $1\le\ell\le m$. This contradicts the eigenvalue equation there. This calculation only rules out these displayed modes for that graph.

## 3. Linear repetitivity by translation

Consider any index rectangle of width and height at most $s$ in the mark array, and take the least positive integer $H$ with $2^H>s$. At most one row and one column in this window have valuation at least $H$. Translating either index by a multiple of $2^H$ preserves all valuations below $H$ and the locations of the exceptional indices. Comparisons involving just one exceptional index are forced.

If both exist, only their mutual comparison remains. At an exceptional index $u$, translation by $2^H t$ adds $3t$ to $(3u+1)/2^H$. Its parity can therefore be set either way. For a true comparison, arrange that the row has valuation exactly $H$. For a false one arrange that the column has valuation exactly $H$ and the row has valuation at least $H+1$. The two choices of translation are independent. With these parities fixed, the pattern repeats on a translate of the grid of periods $2^{H+1}$ in each direction. The spacing is at most $4s$.

The geometric rule is local in this array. Start with uninterrupted two-unit rail columns and the fixed belts, then replace the two columns around each mark by the hub and adjust the two adjacent pairs at their ends. Marks eight or more physical units apart have compatible replacements. A ball of radius $R$ and all its incident tiles are thus determined by an index window of side $O(R+1)$ with a fixed collar. An occurrence of this window gives the same whole tiles by translation by $(8\Delta i,3\Delta j)$. The grid bound and a further allowance for the diameter of the patch give the required ball of radius $CR$ for all large $R$. This argument includes patches centered off the coordinate grid.

## 4. Existence and normalization of the IDS

Use geometric van Hove patches, e.g. squares tending to the plane. Equivalently for the estimates below, the area of every fixed-width boundary collar is negligible relative to area. Only $o(\mathrm{area})$ tiles are affected by choices at the boundary because tile diameters are bounded and tile areas bounded below. In particular these patches also have negligible graph boundary per tile.

For clarity, we prove uniform convergence of the normalized eigenvalue counts. Fixed finite index patterns have uniform frequencies, including when read on any fixed rectangular integer subgrid. Indeed, replace each $v$ by $\min(v,H)$. The resulting mark array is periodic, with a possible change only where **both** indices have valuation at least $H$. The possible errors have density $4^{-H}$ on the index grid. On a fixed subgrid with steps $s_1,s_2$, the upper density of any one shifted error class is at most $s_1s_2\,4^{-H}$, by counting residues. For a fixed finite pattern take the sum over its sites. Each periodic array has uniform frequencies on van Hove sets by counting fundamental cells. Letting $H$ increase proves the assertion by approximation. In applying this to the geometry, the fixed rectangular physical periods of the index grid are 8 and 3.

Assign each tile to the block containing its centroid, using half-open blocks of size $8M$ by $3M$ with integer $M$. Retain whole blocks inside a large window. For fixed $M$ discarded boundary tiles have negligible fraction. Delete all edges between different blocks. Only tiles in a bounded collar of the block edges can be affected, so at most $O(1/M)$ of all tiles, up to a vanishing boundary fraction. A change of rank $h$ changes the eigenvalue count below or at any energy by at most $h$ by min-max. Deleting vertices has the corresponding interlacing bound plus a diagonal adjustment on neighbors, also of bounded rank per deleted vertex. The block matrices have just finitely many types at fixed $M$, with frequencies as proved above. Their normalized counts therefore converge uniformly in energy. The full counts are within $O(1/M)+o(1)$ of these, uniformly in energy. Sending $M$ to infinity proves the uniform Cauchy assertion. The limit is a distribution function since degrees are bounded and the counts are right-continuous. The same proof covers restriction of the infinite operator instead of induced subgraph degrees.

Per unit horizontal length in one strip plus a belt, the tile count is
$(2m+3+L/2)/L=3/2-1/L$. Equivalently, each hub replaces four rail tiles by three. Averaging over rows gives

$$
3/2-\sum_{k\ge0} 2^{-k-1}/(8\cdot 2^k)=17/12.
$$

The tail is controlled by the density of rows of valuation at least $H$, equal to $2^{-H}$, and a uniform bound on tiles per unit length. Dividing by three gives the area density $17/36$. For fixed $k$, the number of complete rail intervals per unit area tends to $2^{-k-1}/(3L)$, since incomplete ones lie within a fixed, $k$-dependent boundary collar. The ratio to the tile density is $3/(68\,4^k)$.

For any finite set of scales their interior eigenvectors survive in the finite restrictions. Their orthogonality and the limiting counts give the corresponding finite sum in (1) as a lower bound, including at repeated energies. For example, subtract counts at $E-\epsilon$ from those at $E$, take the large-window limit, then let $\epsilon$ decrease to zero. Increasing the finite set gives (1). The grids $\ell/(m_k+1)$ become dense in $[0,1]$ in union, so the jump set is infinite. Its guaranteed mass is at least

$$
\frac{3}{68}\sum_{k\ge0}(4\cdot 2^k-2)4^{-k}=\frac4{17}.
$$

## 5. Scope and prior work

[1] D. Damanik, M. Embree, J. Fillman and M. Mei, [Discontinuities of the integrated density of states for Laplacians associated with Penrose and Ammann–Beenker tilings](https://arxiv.org/abs/2209.01443), Definitions 2.1–2.2, Proposition 2.6 and Question 8.5. The local-mode counting principle is familiar. The point here is a single linearly repetitive arrangement of all scales.

[2] B. He and Y. Li, [Tile Laplacians under mutual local derivability](https://arxiv.org/abs/2612.38823), introduction and Section 6, construct arbitrarily many jumps by varying the tiling. Their restriction on support width is for face-to-face tilings. Here arbitrarily long modes have bounded transverse width because the tiling has T-junctions.

The claim concerns the [stated problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007504/) with common polygon edges and plane averaging. The same modes even survive if a contact containing a whole edge of either tile suffices, since any additional edges then join zero tiles. If all positive-length contacts count, a belt tile next to the beginning of a rail sees a nonzero value and cancellation fails. Likewise the proof does not claim an IDS independent of arbitrary abstract graph Følner exhaustions lacking the geometric boundary condition.
