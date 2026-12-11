# All logical Pauli classes have barrier five in the period-seven Xu–Xu memory

For the periodic trivariate bicycle code with \(f=1+x+y\), \(g=1+xy+z\) and \(L=7\), there are 686 physical qubits and 12 logical qubits. **Every nonidentity logical Pauli class has barrier exactly five violated Hamiltonian checks**, minimized over representatives and single-qubit Pauli paths from the identity. If the stabilizer terms are \(-J S\), this is energy \(10J\). The number five counts simultaneous defects, not physical flips or code distance. A separate formula below gives the number of logical qubits for every cubic period. These results characterize a finite benchmark for the three-dimensional passive memory question.

## Code and defect convention

Use coordinates in \((\mathbb Z/L)^3\), two qubits A, B in each cell, and binary coefficient arithmetic. Let \(F,G\) be multiplication by \(f,g\) in the periodic group ring. We present CSS check matrices \(H_Z=[F\;\,G]\), \(H_X=[G^\mathsf T\;\,F^\mathsf T]\). Their product \(H_Z H_X^\mathsf T\) vanishes. Thus a single \(X\) flip on A or B toggles the three sites of a translated \(f\) or \(g\), respectively. The \(X\)-stabilizer generators are precisely the translates of the vector \((g,f)\). Simultaneous inversion of every lattice coordinate and interchange of A and B maps the pure \(X\) syndrome-and-stabilizer problem to the pure \(Z\) one. The opposite standard naming and reciprocal conventions for these generators give equivalent periodic codes.

## Complete exclusion of paths with peak at most four

Build a graph on syndromes (sets of violated \(Z\)-checks). Join \(s\) to \(s\mathbin{\triangle}h_q\) for every qubit \(q\), where \(h_q\) is the triple it toggles, retaining only vertices of weight at most four. Only the connected component of the vacuum can be visited. Give each edge its physical error word \(e_q\) modulo the span of \(X\)-stabilizers. A loop implements a nontrivial logical precisely when its word is nonzero in that quotient.

Here is the complete finite check. Begin with representative zero at the root. For each visited \(s\) and each legal edge \(s\to t\), assign to a new \(t\) the representative of \(s\) plus \(e_q\), modulo the stabilizers. On an already visited \(t\), require equality with its existing representative. The algorithm terminates because the graph is finite. By induction on path length, passage of all equalities implies every path from the root to \(t\) has the same class. In particular every loop at zero is a stabilizer.

| Number of defects | Reachable syndromes |
|---:|---:|
| 0 | 1 |
| 1 or 2 | 0 |
| 3 | 2,744 |
| 4 | 33,271 |

There are 36,016 vertices, 48,020 undirected edges and 12,005 independent graph cycles. Two implementations verified all the equalities with exact integer arithmetic. The first labels paths by anticommutation with a complete dual logical basis, using adjacency lists. The second uses row reduction modulo the *physical stabilizers*, independently of that basis, and tests all 686 possible flips at each vertex (24,706,976 attempts). Both obtain the counts above.

The same exclusion holds for pure \(Z\) paths by the inversion symmetry. For a mixed Pauli path, project every step onto its binary \(X\) part, or onto its \(Z\) part. Each projection is a pure single-qubit path allowing idle steps, and its peak is at most that of the mixed path because the two kinds of defects add. A nontrivial logical endpoint must have a nontrivial projection in this CSS code. This proves the lower bound for arbitrary \(X,Y,Z\) moves.

## Explicit upper paths generating all logical classes

For planar coordinates \(0\le u,v<7\) encode a site by \(u+7v\). Use the following ordered list of 26 single-qubit \(X\) flips:

~~~
0 6 5 13 4 11 18 19 25 31 30 37 29 43 42 35 28 21 15 14 9 3 7 2 1 0
~~~

There are two embeddings, translated by \(a=0,\ldots,5\) in the first lattice direction. Use A at \((a+u,v,0)\) or B at \((a+u,u,v)\), reducing all coordinates modulo seven. In either embedding the syndrome is a triangular planar difference, vanishes after the last flip, and peaks at five. To establish that these are logically complete, Gaussian elimination on \(H_Z\) gives rank 337; inversion gives the same rank for \(H_X\). The code therefore has \(686-2(337)=12\) logical qubits. Take a kernel basis modulo stabilizers and dualize its inverted, species-exchanged copy by binary matrix inversion. The complete physical supports of the resulting symplectic basis are in the attached verification output. Against that basis the twelve loop labels, as binary integers, are

| Embedding | Labels of the six translations |
|---|---|
| A | 1, 3, 6, 12, 24, 48 |
| B | 448, 901, 1797, 3611, 965, 1951 |

These have binary rank 12. The inverted, species-exchanged \(Z\) versions generate the other 12 independent Pauli directions. Concatenating generators costs at most the largest peak: the completed previous paths have zero syndrome. Thus all \(2^{24}-1\) nontrivial logical Pauli classes attain five. The statement concerns the minimum over representatives of a class, not implementing every representative by the listed concatenations.

## Number of logical qubits at arbitrary period

Let \(R_L=\mathbb F_2[x,y,z]/(x^L+1,y^L+1,z^L+1)\) and let \(d_L=\dim_{\mathbb F_2}R_L/(f,g)\). The image of \(H_Z\) is the ideal generated by \(f,g\); \(H_X\) has the same rank by the coordinate inversion and species swap. Hence \(k(L)=2d_L\). Eliminating \(y=1+x\) and \(z=1+x+x^2\) gives
\[
 k(L)=2\deg\gcd\bigl(x^L+1,\ (1+x)^L+1,\ (1+x+x^2)^L+1\bigr).
\]
This counts multiplicity and holds for even and odd \(L\). In characteristic two all three polynomials square when \(L\) doubles, hence \(k(2L)=2k(L)\). If \(q=2^s\) and \(L=q-1\), any root of the first polynomial is nonzero in \(\mathbb F_q\), with multiplicity one. The second removes \(x=1\); the third removes the two roots of \(1+x+x^2\) exactly when \(s\) is even. Therefore
\[
k(2^s-1)=2(2^s-2-2\,\mathbf1_{\{s\ {\rm even}\}}).
\]
In particular \(k(7)=12\) without row reduction. This algebraic derivation independently fixes the number of independent logical directions required in the finite certificate.

## Scope and sources

Xu and Xu introduced and analyzed this particular family, proved an asymptotic criterion for partial self-correction, and simulated thermal dynamics at sizes including seven. We credit the code and those results to them. Our quantitative claim is the exact finite barrier for every logical class with explicit upper paths and reproducible lower exclusion. Neither an exact finite barrier nor the dimension formula proves a diverging memory lifetime at fixed positive temperature. The thermodynamic question includes bath dynamics, scalable recovery and perturbations.

[Public question PC-251](https://openrsi.foundation/openrsi-physics/#commons/p/PC-251) · [Xu and Xu, model, logarithmic barrier criterion and thermal simulations](https://arxiv.org/abs/2611.06469) · [Brown et al., review](https://doi.org/10.1103/RevModPhys.88.045005) · [Balasubramanian, Davydova and Lin, a different three-dimensional construction](https://arxiv.org/abs/2605.10943)
