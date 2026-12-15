# A finite geometric ingredient

The convex deltahedra classification of Freudenthal and van der Waerden (1947), [list and bibliography](https://mathworld.wolfram.com/Deltahedron.html), is the external classification used in [Theorem 1](proof.md). It concerns actual equilateral triangular facets, with no coplanar subdivisions. Here is the distance verification for its eight members. Normalize the edges to length two.

* The tetrahedron has no nonedges. The triangular, square (octahedral) and pentagonal dipyramids have regular equators of circumradius $R=1/\sin(\pi/n)$, $3\le n\le5$. Equatorial diagonals exceed two. The pole separation $2\sqrt{4-R^2}$ exceeds two since $R^2\le2+2/\sqrt5<3$.
* For the regular icosahedron take cyclic permutations of $(0,\pm1,\pm\phi)$ with $\phi=(1+\sqrt5)/2$. Distinct distances are $2,2\phi,2\sqrt{1+\phi^2}$.
* The triaugmented triangular prism has regular triangular layers of radius $2/\sqrt3$ at heights $\pm1$. The three added square-pyramid apices have radius $1/\sqrt3+\sqrt2$ at height zero, opposite the three equatorial directions of the prism. Their mutual distances are $\sqrt3(1/\sqrt3+\sqrt2)>2$. Distance to either nonincident prism vertex at the opposite direction is greater than $2$ already in horizontal projection. Remaining nonedges of the prism are square diagonals.
* The gyroelongated square dipyramid has square layers of radius $\sqrt2$ rotated by $\pi/4$ relative to one another, separated vertically by $\sqrt{2\sqrt2}$. Each pole is $\sqrt2$ above or below the corresponding square. The only pairs at distance two are successive ring vertices, facing ring neighbors at angular separation $\pi/4$, and a pole with its own ring. Opposite-ring pole distances exceed two already vertically.
* For the snub disphenoid use the [coordinate description](https://en.wikipedia.org/wiki/Snub_disphenoid#Cartesian_coordinates) with
$$
 r=\sqrt q,\quad s=\sqrt{(1-q)/(2q)},\quad t=2rs,\qquad
 2q^3+11q^2+4q-1=0,\quad .16<q<.18 .
$$
The bracket follows by substitution and strict monotonicity. The four pairs of positions are
$$
 A=(\pm t,r,0),\quad B=(0,-r,\pm t),\quad
 C=(\pm1,-s,0),\quad D=(0,s,\pm1).
$$
Here $t^2=2-2q$, $s^2-1-q=t$ by squaring and using the cubic with positive sign. In particular $t>1$ and $s>1$. The squared distances $AB$, $AD$, and same-sign $AC$ are respectively $2t^2+4r^2$, $t^2+(s-r)^2+1$, and $(t-1)^2+(s+r)^2$, all four. The symmetry interchanging the first and third axes while negating the second takes $A,C$ to $B,D$. The two internal pairs $CC,DD$ have length two. The other $AC,BD$ squared distances increase by $4t$, the $CD$ squared distances are $2+4s^2$, and $AA,BB$ have length $2t$. This accounts for 18 unit-scale edges after rescaling and ten longer pairs.

Thus all nonedges in the list have length strictly larger than a side. The calculation is only needed in the vertex step. The explicit mesh and its optimization do not use the classification.
