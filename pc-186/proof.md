# A sharp sign-free interval for plaquette replacements on the two-column cylinder

Consider one staggered SU(3) field at strong-coupling order $\beta^0$ on the open-space, antiperiodic-time $2\times8$ cylinder with $2am_q=1$. Write $z>0$ for baryon fugacity and $X=z+z^{-1}$. Within the Physics Commons replacement class, a single replacement sums at most 32 local members of one plaquette while retaining the common exterior configuration and crossing occupations.

**Theorem.** The largest $X$ through which these replacements can make all weights nonnegative is exactly **3103**. One fixed family of 16 disjoint groups works simultaneously for $2\le X\le3103$. Above 3103 even groups chosen anew at that fugacity leave a negative weight. In particular the residual phase-quenched excess at $z=256$ is zero. For $z\ge1$ the endpoint in fugacity is $(3103+\sqrt{3103^2-4})/2$.

## Bag census

Use sites $2t+x$. The baryon-bag determinant and the complementary monomer and dimer factors follow Gattringer. An unoccupied complementary site with no complementary neighbor would require a three-quark monomer, which is outside the bag-complement representation. Removing masks with such a site leaves 27,534 of the 65,536 masks. Checking this superset suffices. [Gattringer, Eqs. (19), (27), (41), (43)](https://arxiv.org/abs/1802.09417)

Every bag determinant is reciprocal in $z$ by bipartite site parity and transposition. It is at most quadratic in $X$. A term of net temporal winding two would have to cross each time cut twice in the same direction, using both temporal bonds. Conservation of the permutation flow forces all sites into the bag. Thus a proper bag has a polynomial $A+BX$ whose coefficients follow from determinants at $z=1,-1$, where $X=2,-2$. At $z=1$ all these determinants are positive: the staggered matrix is the identity plus a real skew-symmetric matrix. For the full bag a third exact determinant at $z=2$ gives $37636+388X+X^2$.

The integer determinant census gives exactly eight negative-slope masks. They are time rotations of the mask with successive two-bit rows $(3,2,2,2,3,1,1,1)$ and polynomial $123-X$. The complement consists of two disjoint paths on three vertices. Each path admits consecutive dimer occupations $(1,1),(1,2),(2,1)$ of respective weights $6,3,3$. Every other physically feasible bag has nonnegative slope and positive weight at $X=2$. Consequently the unmodified excess is $2\cdot8\cdot144\max(0,X-123)$. This reproduces the published-bag specialization 306441 at $z=256$. [Independent integer determinant enumeration](regroup.py)

## Construction

Take the displayed mask as representative. The first complementary path occupies sites $2,4,6$. Write $k$ for the occupancy on bond $(2,4)$. Apply the following rules and all eight time rotations. Number the sites within a plaquette as left and right on its first row followed by left and right on its second. List internal edges as the two rungs followed by the two temporal bonds.

| Case | Start time | Negative member's internal dimers | Fixed crossing occupations | Root of the grouped polynomial in $X$ |
|---|---:|---|---|---:|
| $k=1$ | 0 | $(0,0,0,0)$ | $(0,0,1,0)$ | $3103$ |
| $k=2$ | 1 | $(0,0,2,0)$ | $(0,0,1,0)$ | $14791/3$ |

The second rule uses that $k=2$ forces the next occupation of this path to equal 1. Each row keeps its negative member and adds 31 constant, positive local members. The file lists every local member and the exact coefficients. To reproduce the selection, process all rotations of the first row and then those of the second. From the legal constant candidates compatible with prior groups, take the 31 largest interior weights after multiplication by the bag determinant. Break ties by the local bag mask followed by the four dimer occupations. Two patterns with the same full bag can overlap only when the dimer assignments agree on every edge fixed by both. The generator checks this condition for every pair. The official checker checks the identities, disjointness and existence of exterior completions independently. [Full certificate](submission/weights.json)

Every group polynomial has negative slope and the positive root stated in the table, so its weight is nonnegative up to that root. Both rules together cover every potentially negative atom, and all the other ungrouped weights stay positive where their exterior factors are positive. This proves simultaneous positivity through $X=3103$. The number of groups is within the statement's limit of 128.

## Obstruction

Fix the representative bag and put one dimer on each of the four complementary edges. This complete atom has nonzero exterior weight for every one of its possible plaquette descriptions and is negative for $X>123$. A group containing it has one of eight possible plaquettes. The exterior bag, crossing dimers and the member itself are then fixed. Enumerate the $16\cdot3^4$ possible local descriptions before discarding illegal ones. Every legal member with a *different* full bag has constant positive polynomial. Any additional member with the same negative bag can only decrease the grouped weight when $X>123$.

To maximize the root for this particular atom, one can therefore allow even the 31 largest constant partners in that context, irrespective of what any other group uses. Divide their sum by the absolute slope of the fixed negative member and add 123. The resulting exact upper bounds are

| Plaquette start | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Upper bound on $X$ | 3103 | $7871/3$ | $7871/3$ | 3103 | 3103 | $7871/3$ | $7871/3$ | 3103 |

The largest entry is 3103. For larger $X$ this atom must either stay negative by itself or belong to a group with negative total. In fact the eight rotations give an excess of at least $576(X-3103)$ above the endpoint: the original all-single-dimer atom has complementary factor $6^2=36$, and a group containing one such rotation cannot contain another, since every other full bag available in that context has constant determinant. Counting just that fixed exterior completion of each negative group yields the stated lower bound, including the factor two for phase-quenched excess. [Eight-context exhaustive calculation](audit.json)

The certificate is specific to this finite geometry, mass, gauge order and group-size limit. Gattringer derives the underlying baryon-bag expansion. De Forcrand and Fromm use the Karsch–Mütter reorganization. Bloch, Bruckmann and Wettig's positive subsets in $0+1$ dimensions act on center-related gauge configurations. These are different grouping rules. No proof extending the present threshold to general spatial volume, coupling or quark mass is supplied. [Gattringer](https://arxiv.org/abs/1802.09417), [de Forcrand and Fromm](https://arxiv.org/abs/0811.1931), [Bloch, Bruckmann and Wettig](https://arxiv.org/abs/1310.6645)
