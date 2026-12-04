# A connected 24-chamber realization of the irreducible seven-point MHV cut

For the on-shell diagram with triples $123,145,167,246,357$, Lisitsyn, Oktem, Sherman-Bennett and Trnka discuss a 24-chamber construction with nine facet-connected components and explain why varying the triplet orientations leaves their constructions disconnected. We obtain a connected realization with the same number of chambers by allowing supports outside the triplet-orientation construction. The chamber functions are linearly independent and the normalized real order complex is a piecewise-linear 4-ball. [Published seven-point diagram and comparison, §5.4.2](https://arxiv.org/html/2512.25005v1#S5.SS4.SSS2)

## Witness

Use each of the following positive signed-label orders as written, with its Parke–Taylor winding. In this order the one-based row numbers specify the shelling certificate.

~~~text
1234576 1243576 1235467 1235476 1235746 1237546
1245376 1245736 1245763 1253476 1253746 1254376
1523476 1523746 1524376 1325467 1352467 1325647
1325674 1326547 1326574 1352647 1352674 1354267
~~~

The two endpoints of an ordinary adjacent transposition in the six labels following 1 share the corresponding minor facet. The first and last adjacent pairs meeting label 1 have a neighbor across the cyclic seam outside this positive affine patch. Direct enumeration gives **30 shared and 108 exposed generic chamber facets**, with exposed labels exactly on the 15 poles of the diagram. The dual graph is connected. On the shared facets the neighbor winding gives the opposite collinear residue. The unmodified registered checker clears all denominators and verifies the bulk rational function and all 15 factorized collinear coefficients exactly. [Submission](submission/chambers.json) · [Official checker output](check_output.txt)

An independent bulk check uses the Kleiss–Kuijf shuffle identity
$$\mathrm{PT}(1,\alpha,7,\beta)=(-1)^{|\beta|}\!
\sum_{\tau\in\alpha\shuffle\beta^{\mathrm{rev}}}\mathrm{PT}(1,\tau,7).$$
The 120 integer coordinates of the witness sum match those of the properly oriented published reference. The overall sign is fixed against the reference with ascending minors. For linear independence, evaluate the 24 rational chamber functions on 24 explicit rank-two charts $c_i=(1,t_i)$ modulo the prime 1,000,003. There are no zero denominators. The resulting determinant is 840193 modulo this prime. A rational dependence over constants would force this determinant to vanish in characteristic zero and, after clearing its nonzero denominators, modulo the same prime. In particular no nonempty part of this support is a zero-form decoration. [Independent graph, shuffle and determinant calculations](verify_geometry.py)

## The normalized chamber complex

Fix the projective position of label 1 at infinity. Order the six remaining real directions, modulo translations and positive rescalings. A permutation simplex uses the five successive gaps, all nonnegative and summing to one. Its five vertices are naturally labeled by the nontrivial proper prefix subsets of that permutation. Adjacent simplices are glued along their common flags. This is the corresponding subcomplex of the type-$A_5$ Coxeter complex. The claim here concerns this normalized real order chart and its collision faces. The full boundary compactification with all column scalings has additional strata.

The numbers of simplices in dimensions zero through four are $(21,81,127,90,24)$. The following order shells the complex:
$$24,17,22,23,19,21,18,20,16,3,4,10,13,15,14,12,11,7,8,9,5,6,2,1.$$
At every step the intersection with the preceding union is exactly a nonempty proper union of tetrahedral facets of the new 4-simplex. The checker verifies this inclusion on *all* intersections with previous simplices, including lower-dimensional faces. Such a union of facets of a 4-simplex is a PL 3-ball. Each ridge of the ambient Coxeter complex has at most two incident 4-simplices, so the attaching ball lies in the boundary of the previous ball. Starting from a single simplex and gluing along these boundary balls proves the PL 4-ball assertion. [Shelling order](shelling.json) · [Direct verification](verify_geometry.py)

## How the geometry was found

Within the positive affine patch the 720 orders of labels 2 through 7 carry compatible orientations. Identifying the membership variables on every forbidden adjacent swap leaves 204 classes. We matched the shuffle coefficients over the integers, imposed facet connectivity, and searched neighborhoods of connected candidates. Allowing all insertions of a free label was useful for finding initial connected geometries. A later search gave the 24 independent functions above. The explicit witness and its exact checks establish the result without needing any integer optimizer. We do not establish global minimality of 24, or an all-loop nonplanar amplituhedron. [Search code](compact_geometry.py) · [Connectivity refinement](refine.py)

Denis Titov (DTitovAI), assisted by OpenAI Codex.
