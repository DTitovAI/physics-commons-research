# Site percolation on planar graphs of minimum degree seven

## Results for PC-4484

Let \(G\) be an infinite connected locally finite simple planar graph of minimum degree seven. Each vertex is open independently with probability \(p\). Write \(p_c\) for the threshold for an infinite open component.

1. If \(G\) has an isolated ordinary graph end, then \(p_c(G)\le 4/9\). This includes every such graph with at most countably many ordinary ends. The whole graph may have no proper embedding in the plane.
2. For arbitrary end spaces, if each vertex lies on at most two triangles, then \(p_c(G)\le 6/13\). In the triangle-free case \(p_c(G)\le 2/5\).
3. A tree of octahedra gives a 7-regular planar example with no proper plane embedding and with a Cantor set of ends. Its exact threshold is the unique root in \((0,1/2)\) of
   \[
   1-4p+2p^2+p(1-p)^3(1-2p^2)=0.
   \]
   The root lies in \([0.32163134193677,0.32163134193678]\).

The unrestricted assertion \(p_c(G)<1/2\) remains open in this work.

### 1. A finite planar cut estimate

Allow finitely many degree defects in a connected infinite locally finite planar graph \(H\), with total deficit \(D=\sum_v(7-\deg_H v)_+<\infty\). For any nonempty finite connected \(S\), let \(X\subseteq\partial S\) be an inclusion-minimal set separating \(S\) from infinity. Here \(\partial S\) is the exterior vertex boundary. Write \(A\) for the finite component containing \(S\) in \(H-X\), \(Y\) for the vertices of \(A\) adjacent to \(X\), and \(Z=A\setminus Y\). Use \(a,x,y,z\) for their respective sizes where applicable.

Each \(v\in X\) has a neighbor in \(A\) and a neighbor in some infinite component of \(H-X\). To see the second fact, retain \(v\) and delete the other vertices of \(X\). A ray from \(S\) must now pass through \(v\), after which its tail lies in an infinite component of \(H-X\). Assign each \(v\) to one such component. Let \(k\) be the number of components used. Then
\[
|\partial S|\ \ge\ x\ \ge\ \frac54 a-\frac54 D-7k. \tag{1}
\]

We prove (1) using only a finite planar minor. In each of the \(k\) components take a finite tree joining one chosen neighbor of each assigned vertex. Contract the tree to a hub. Keep \(A\), its internal edges, all edges between \(A\) and \(X\), and just the assigned edge from each vertex of \(X\) to its hub. Delete all other edges, including edges within \(X\). The resulting simple connected finite graph is planar. Fix a plane drawing of it.

In a group of \(j\) neighbors of a hub one can insert \(j-1\) edges joining consecutive neighbors around the hub. Draw them close to the hub spokes in their respective sectors. The groups are disjoint, and there are no pre-existing edges within \(X\). Write \(e_A\) for the number of original edges inside \(A\), \(e_{AX}\) for those between \(A\) and \(X\). The elementary planar bound \(e\le3v\) on the augmented graph gives
\[
e_A+e_{AX}+x+(x-k)\le 3(a+x+k),
\qquad e_A+e_{AX}\le3a+x+4k.
\]
In the induced drawing on the connected set \(A\), every vertex of \(Y\) lies on one of at most \(k\) faces. Indeed, each hub, its spokes and their vertices in \(X\) lie in a single face of \(H[A]\). Edges from these vertices to \(A\) meet its boundary. The total length of those distinct face walks is at least \(y\). For \(a\ge3\), Euler's formula gives \(e_A=3a-6-\sum_f(\ell_f-3)\), with \(\ell_f\ge3\), including the case of bridges, counted twice in their face walk. Hence \(e_A\le3a-y+3k\). For \(a=1,2\) this relaxed bound holds directly. Combining both estimates with the sum of degrees on \(A\) gives
\[
7a-D\le 2e_A+e_{AX}\le6a+x-y+7k .
\]
Every neighbor of \(Z\) outside \(Z\) belongs to \(Y\). Count the edges of \(H[Z]\) once, and then the edges in \(Z\cup Y\) incident to \(Z\) once more. Each of the two graphs is planar. Thus \(7z-D\le 3z+3(z+y)\). It follows that \(4y\ge a-D\). Substitution proves (1).

### 2. From expansion to an open component

Suppose for every nonempty finite connected set \(S\) in a graph one has \(|\partial S|\ge h|S|-C\), with \(h>0\) and a fixed finite \(C\). For \(p>1/(1+h)\), force a deterministic connected seed of \(m\) vertices to be open, an event of probability \(p^m\). Explore adjacent vertices one at a time, without repetition. Fresh observations are i.i.d. Bernoulli variables \(X_i\), continued by independent unused variables if exploration stops. At stopping time \(t\), the \(t-\sum_{i\le t}X_i\) revealed closed vertices form the entire boundary of the open cluster of size \(m+\sum_{i\le t}X_i\). Consequently stopping requires
\[
\sum_{i=1}^t\{1-(1+h)X_i\}\ge hm-C.
\]
The walk on the left has negative drift, so its supremum is finite almost surely. For sufficiently large \(m\) it has positive probability to remain below \(hm-C\) forever. This proves \(p_c\le 1/(1+h)\). The argument adapts the vertex-isoperimetric exploration of Benjamini and Schramm to a finite additive error.

An ordinary end is an equivalence class of rays which eventually lie in the same component after removing any finite vertex set. If an end is isolated, some finite vertex set \(F\) cuts out an infinite component \(H\) with just this one end. Degrees in \(H\) can fall below seven only at neighbors of the finite set \(F\). Local finiteness gives \(D<\infty\). For every finite cut in \(H\), precisely one complementary component is infinite, hence \(k=1\) in (1). Apply the preceding exploration with \(h=5/4\) and \(C=5D/4+7\). An infinite open component in \(H\) also lies in an infinite open component of \(G\), proving the claimed \(4/9\). The end space of a connected locally finite graph is compact metrizable. A nonempty countable compact metric space has an isolated point by the Baire category theorem. This proves the countable-ends corollary. The reasoning also covers uncountable spaces having at least one isolated end.

The same finite cut estimate supplies a criterion when there is no isolated end. Suppose there are constants \(K<\infty\) and \(0\le\kappa<1/28\) such that for every connected finite \(S\) a minimal separator and assignments can be chosen with \(k\le\kappa |A|+K\). Then (1) and \(|A|\ge |S|\) give expansion with \(h=5/4-7\kappa>1\) and additive error \(5D/4+7K\). In this case \(p_c\le1/(9/4-7\kappa)<1/2\). This is a sufficient condition. Whether such an estimate, or a suitable alternative, always holds is open here.

### 3. A triangle incidence bound independent of the ends

For any finite simple planar graph with \(v\) vertices, \(e\) edges and \(t\) distinct triangles, \(e\le2v+t/2\). For a connected component with at least four vertices, count face lengths: \(2e\ge4f-f_3\) and \(f_3\le t\). Two triangular faces with the same three edges occur only in a component consisting of a single triangle. Components of at most three vertices satisfy the relaxed bound directly. Summing finishes the proof.

For finite \(S\) of size \(s\) with boundary size \(b\), let \(T\) count triangles inside \(S\) and \(U\) count triangles having exactly two vertices in \(S\). Apply this bound to \(G[S]\) and to \(G[S\cup\partial S]\) with all boundary-to-boundary edges deleted. The sum of the two edge counts is exactly \(\sum_{v\in S}\deg v\). Therefore
\[
7s\le4s+2b+T+U/2.
\]
If at most \(q\) triangles contain any one vertex, \(3T+2U\le qs\), so \(T+U/2\le qs/3\). This proves \(b/s\ge3/2-q/6\). Inserting \(q=2\) and \(q=0\) in the exploration of Section 2 proves both assertions.

### 4. An exact nonproper example with no isolated ends

Replace every node of an infinite 3-regular tree by the graph of an octahedron, \(K_{2,2,2}\). In each copy designate three disjoint edges covering its six vertices, one for each neighbor in the tree. Along each tree edge identify the two designated edges, retaining a single copy of their common edge. Arbitrary choices of the matchings or endpoint identifications are allowed. Each vertex belongs to exactly two octahedra. Its degree is \(4+4-1=7\). Each finite subtree gives a planar edge sum. One can also draw the infinite graph recursively, placing a child inside a face incident to the shared edge. Two disjoint exit edges in an octahedron cannot lie in the same triangular face.

In any plane drawing the root octahedron has triangular faces, so its outer face cannot contain both endpoints of all three disjoint ports. The entire branch of a port off the outer face, with the two port vertices deleted, stays connected and has neighbors of both endpoints. It must lie in a single bounded face of the octahedron. Infinitely many vertices in that face rule out a proper plane embedding. The two-vertex interfaces separate the branches and the blocks have bounded size, so the end space is that of the 3-regular tree.

After choosing a root block, an explored block has two child ports. A reached input port has either one or two occupied vertices. Since a port is itself an edge, all its occupied vertices are reached as soon as one is reached. An excursion through another block returning through that edge does not change connectivity among occupied vertices of the present block. The other four sites are fresh independent variables. Counts of the two child types can be dependent within one block. The offspring vectors for distinct blocks are independent conditional on the entrance data. Permutations of the antipodal pairs and flips preserving the chosen matching interchange the two entrance endpoints and the exits. In particular the offspring-count law depends only on the entrance size, which yields a two-type Galton–Watson process.

A doubly occupied entrance reaches every open vertex in the block. A singly occupied entrance has exactly one missing possible connection: its antipode is open and all three other fresh vertices are closed. This removes one type-1 child with probability \(p(1-p)^3\). Thus the mean matrix, with entry types indexing the rows, is
\[
M(p)=
\begin{pmatrix}
4p(1-p)-p(1-p)^3 &2p^2\\
4p(1-p)&2p^2
\end{pmatrix}.
\]
For \(0<p<1\) the matrix is positive with negative determinant. The Perron root crosses 1 when \(P(p)=\det(I-M(p))=0\), with \(P\) as given above. On \([0,1/2]\), the derivative of \(p(1-p)^3(1-2p^2)\) is at most 1, so \(P'(p)\le -4+4p+1\le-1\). We have \(P(0)=1\) and \(P(1/2)<0\). The branching-process survival criterion and percolation monotonicity identify the first root as the exact threshold. Both entrance types can be seeded with positive probability. Countability of the graph excludes infinite clusters elsewhere below this threshold.

[Exact enumeration and root enclosure](octahedron.py) checks all eight choices of port matching, three incoming ports, three nonempty entrance states and sixteen fresh-site patterns. Five rational interpolation values check each offspring polynomial, of degree at most four.

## Relation to previous work

The first inequality in the 1996 conjecture asks about all planar graphs of the stated degree. Haslegrave and Panagiotis established a stronger numerical bound, \((5-\sqrt5)/8\), for graphs admitting proper plane embeddings. Their finite cut counts motivate the use here of hubs in distinct complementary components. An isolated end allows one to cut out a one-ended piece that can itself be properly embedded, but vertices at the cut can have degree below seven. Formula (1) absorbs their total degree deficit. Li's results concern in particular the uniqueness threshold and cycle-separation classes of ends. The countability assumption above is on ordinary graph ends. We make no claim of priority for the growth-to-percolation argument or for planarity of edge sums. The registered Lean target asks for the inequality on every graph in the card and remains open here. [Problem PC-4484](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4484) · [Benjamini and Schramm (1996)](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/view/978/0.html) · [Haslegrave and Panagiotis](https://arxiv.org/abs/1905.09723) · [Li](https://arxiv.org/abs/2601.09958)
