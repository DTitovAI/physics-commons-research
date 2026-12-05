# Dimer stability for connected groups of up to seven triplets

Denis Titov, independent researcher. Physics Commons Frontier 98, 5 December 2026.

## Statement

Use intradimer exchange $J=1$, in-plane exchange $g=63/100$, and interlayer exchange $h=9/100$. Let $E_D=-3N/8$ be the energy of the product of dimer singlets on an even periodic box with $N$ physical spins. The lattice, Hamiltonian and elementary normalization are specified below. All three side lengths at least 32 suffice for this proof.

Measure the commuting projections $Q_i$ onto spin one on the dimers. A pattern $X$ is the set of triplet outcomes. Connect two occupied dimer centers that are nearest neighbors in the three-dimensional dimer lattice. Write $k(X)$ for the number of connected components. Let $K$ be the diagonal operator with those eigenvalues, $P_7$ the sum of all pattern projections in which **each** component contains at most seven dimers. The total number of triplets is unrestricted.

**Theorem 1.**
$$
  P_7(H-E_D)P_7 \ \succeq\ \frac{1}{200}P_7 K P_7 .
$$
This includes coherent superpositions of different positions, shapes and numbers of triplets and arbitrary spin entanglement. The singlet product is the unique minimizer of the compression. Any state of the full model with mean energy strictly below $E_D$ must assign positive probability to a connected component with at least eight triplets. The compression generally couples to its complement under $H$. The theorem leaves the unrestricted ground-state question open. In physical units the lower bound is $J/200$ per component.

## Dimer geometry and matrix elements

A dimer is anchored at a square with lower left corner $(x,y,z)$, $x\equiv y\bmod 2$. Its diagonal is rising if $x+z$ is even, falling otherwise. In-plane unit edges have exchange $g$. Between dimers with the same anchor in successive layers, all four endpoint pairs have exchange $h$. Set $T_i=S_{i,1}+S_{i,2}$ and $Q_i=S_{i,1}\cdot S_{i,2}+3/4$. The shifted Hamiltonian in units of $J$ is
$$
  \sum_i Q_i
  +g\sum_{i\to j}T_i\cdot S_{j,e(i,j)}
  +h\sum_{\{i,j\}\ {\rm vertical}}T_i\cdot T_j .
$$
Each of the other two corners of a dimer square is an apex belonging to another dimer $j$. This gives two outgoing triangles at $i$ and covers each in-plane physical edge once. In center coordinates $u=(x-y)/2,\ v=(x+y)/2,\ z$, the two outgoing arrows are along the first axis when $u+v+z$ is even and the second axis otherwise. The undirected center graph is the simple cubic lattice.

In a fixed triplet pattern the diagonal block is $|X|I$ plus $g/2$ times the spin-one dot product for each occupied planar pair and $h$ times the dot product for each occupied vertical pair. Only an occupied planar source can create or remove one target triplet. On an edge $i\to j$, write $C=P_{11}(T_i\cdot S_{j,e})P_{10}$; the subscripts specify the occupations at $i,j$. On the source-triplet, target-singlet space, $C^\dagger C=I/2$. On two triplets, $CC^\dagger=\Pi_1/2$, where $\Pi_1=(I-\mathbb P_{ij})/2$ projects on their total-spin-one subspace and $\mathbb P_{ij}$ exchanges their spin-one labels. The first identity follows from the singlet second moment $\langle S_{j,e}^a S_{j,e}^b\rangle=\delta_{ab}/4$ and $T_i^2=2$. Spin covariance identifies the three-dimensional image with total spin one, with multiplicity one. The opposite endpoint changes the sign of $C$. [Independent four-spin rational identities and physical bond count](verify_local.py)

## Lower bound by components

Write $u_X$ for the vector of amplitudes in sector $X$, and $v=u_{X\cup\{j\}}$, $u=u_X$ for one allowed transition. Completing a square gives, for every $\lambda>0$,
$$
   2g\,\operatorname{Re}\langle v,Cu\rangle \ \ge\
    -\lambda\lVert u\rVert^2-\frac{g^2}{2\lambda}\langle v,\Pi_1 v\rangle .
$$
Use this for each allowed transition and each of its directed sources separately. For its lower pattern let $C_0$ be the connected component containing $i$, let $A=C_0\cup\{j\}$, and let $p$ be the number of planar neighbors of $j$ in $C_0$. Use
$$
 \lambda=b(C_0)\,[1+(p-1)/2]\,m(A).
$$
Here $b$ is a positive rational on every directed graph type of size one through six. The extension multiplier $m$ is one except at thirteen specified types. Both are recorded in [the rational weight file](weights.json). Vertical edges are undirected and have a distinct color.

For an embedded component $G$ of size below seven, bound its outgoing cost by summing $\lambda$ over all directed arrows from $G$ to an exterior site, ignoring any other components. This may include a transition whose merged component is too large, which only lowers the bound. Take the maximum $d(G)$ over all embeddings with the same graph type. For size seven set $d(G)=0$, since every addition from that component leaves the compression.

For an incoming edge in an upper component $G$, delete the target $j$. The component of $i$ in $G\setminus\{j\}$ recovers the exact lower $C_0$, even if the transition joined several components. Retain the corresponding pair penalty within $G$. The remaining operator bound for that component is
$$
 B_G=(|G|-d(G))I
 +\sum_{i\to j\ {\rm in}\ G}
 \left[\frac g2 T_i\cdot T_j-\frac{g^2}{4\lambda_{ij}}(I-\mathbb P_{ij})\right]
 + h\sum_{\{i,j\}\ {\rm vertical\ in}\ G}T_i\cdot T_j .
$$
The original diagonal block and all incoming penalties are additive in the components. Bounds for different components act on their own spin factors. Thus $B_G\succeq I/200$ for every type gives Theorem 1 by summing over every pattern. The empty sector has energy zero after the shift.

## Exhaustive finite certificate

[Verifier](verify_clusters.py) · [Per-size counts](cluster_verdict.jsonl)

1. Start with a single center. Add one of the six axial neighbors to every existing connected set and normalize by translations only. Deleting a leaf of a spanning tree shows by induction that every connected shape occurs. Its two parity embeddings cover the two arrow orientations. For sizes one through seven this gives respectively 1, 3, 15, 86, 534, 3,481 and 23,502 fixed shapes. Each active component and its one-site extensions lift from the stated periodic boxes to this same graph. For example, a cycle of at most 16 axial steps cannot have a nonzero physical period when all side lengths are at least 32. Coordinate differences per step have absolute value at most one.
2. Color refinement followed by permutations of every residual color class gives a canonical directed, colored graph key. Outgoing maxima are collected over *all* fixed shapes before graph-identical matrices are merged. The numbers of distinct verified matrices are 1, 2, 6, 24, 99, 490 and 2,534, totaling **3,156**.
3. Each $B_G$ commutes with $SU(2)$. Its tensor factors have integer spin, so each irreducible representation contains a zero-magnetization vector. It suffices to verify $M=B_G-I/200$ in magnetization zero. Here a spin dot product has diagonal $m_i m_j$ and entries one for allowed single-unit transfers. Exchange permutes the two labels.
4. Set $q=2^{21}$. Multiply the rational coefficients of $M$ by $q^2$ and floor individually to form an integer matrix $D$. The absolute row sums of $q^2M-D$ are at most $1+5|E|$, since the row norms of a dot product and of $I-\mathbb P$ are bounded by three and two. Direct diagonal dominance proves 2,436 cases. In the other 720, a numerical Cholesky factor only proposes an integer $L$. The verifier forms $D-LL^\mathsf{T}$ exactly and requires its diagonal to exceed the sum of absolute off-diagonal entries by at least the same error bound. This proves positive semidefiniteness of $M$. The code bounds all fixed-width integer products and sums before relying on them. Every shape passes.

## A complementary bound for fixed occupation parity

Let $N_t=\sum_i Q_i$. For a state supported in one parity of $N_t$, or a density matrix block-diagonal in this parity, the occupation-changing terms have zero expectation. For a fixed pattern and an occupied center, write $A,B$ for the sums of its occupied planar and vertical neighbors' spins. Its incident exchange is
$$
 hT_i\cdot(A+B)+(g/2-h)T_i\cdot A .
$$
A spin one coupled to a bath of at most $m$ spin-one sites has $T_i\cdot T_{\rm bath}\ge -(m+1)$ by angular-momentum addition. Use $m=6,4$ respectively and count each edge twice. It follows that
$$
 \langle H-E_D\rangle \ge (1-5g/4-h)\langle N_t\rangle
     =\frac{49}{400}\langle N_t\rangle .
$$
This applies to arbitrarily large connected triplet regions within the stated parity condition.

An independent limitation on layer/column proofs of the unrestricted target is given in [the second theorem](separation.md). The official checker result for the unrestricted control point $g=12/25$ is documented in [the reproduction guide](README.md).
