# A local extension without the adjugate symmetry, and examples

Notation is as in [the main proof](proof.md). All word lengths are cumulative.

## 1. An obstruction using short paths and two incoming neighbors

Now take an arbitrary generating space $V$ containing $I$ and $A=\operatorname{diag}(\lambda_j I_2)$ with distinct labels. The following result requires neither the adjugate symmetry of the generators nor nonzero overlap with every block. It uses the degree restriction of [Vorotnikov et al., Proposition 7.1](https://arxiv.org/pdf/2612.41381v1#page=16).

For each starting vertex $i$ choose $B\in V$, possibly different for different starts. Use the directed graph with $k\to j$ if $k\ne j$ and $B_{jk}\ne0$. Use (3) of the main proof with directed distances from $i$, only for reachable vertices. Let $U_i$ consist of $i$ and the vertices with $D_{ji}\ne0$.

Pick any finite list of matrices $M\in V$. On $U_i$ retain the arrows $k\to j$ of each $M$ for which the whole block row $j$ of $M$ has at most two nonzero off-diagonal blocks. Both endpoints must be in $U_i$. An arrow carries the matrix $M_{jk}$.

**Local criterion.** Suppose that for every starting vertex $i$ one can arrange either of the following.

* A retained arrow has a nonzero singular label.
* Some closed walk of retained invertible arrows has nonscalar product. For a backwards traversal use the inverse of the label, even if a separate opposite arrow exists. Later factors act on the left.

Then $L_{2n-2}=M_n(\mathbb C)$.

**Proof.** Suppose the bound fails. By the cited proposition every member of $V$ has minimal polynomial degree at most $m=n/2$. The flag and trace argument of Section 2 of the main proof applies with this degree bound in place of isotropy. It gives (1).

For every $M\in V$ consider $A+tM$. The degree bound and root clustering give exactly $m$ eigenvalues of algebraic multiplicity two for small $t$, all semisimple. The analytic frames of Section 4 of the main proof therefore exist here as well. On branch $j$, the row $j$ equation with the normalized frame is

$$
\lambda_j I_2+t\sum_k M_{jk}R_k(t)=\mu_j(t)I_2.
$$

Since $R_k(0)=0$ for $k\ne j$, differentiation at zero gives $M_{jj}=\mu_j'(0)I_2$. This is true for every $M$ without any symmetry assumption.

Choose $i$ with $Q_iT\ne0$ and take the specified $B$. The spectral projector $P_i(t)$ of $A+tB$ remains active, meaning $P_i(t)T\ne0$, for small $t$ by continuity. For all sufficiently small nonzero $t$, the frame has nonzero rows at every vertex of $U_i$, by the directed version of (3). For a vertex with no directed path the Taylor coefficients vanish to every order, by the same induction. Fix such a nonzero $t$. At each $j\in U_i$, (1) and the two by two line argument in Section 3 make $R_j$ invertible and put $(MR)_j,(MAR)_j$ in $\mathbb C R_j$.

Subtract the diagonal terms, already in that line. There are at most two remaining summands in each retained row, with weights $1$ in the first equation and $\lambda_k$ in the second. Solving this scalar system shows $M_{jk}R_k\in\mathbb C R_j$ on every retained arrow. This works even if a second neighbor is outside $U_i$. Thus every retained label has the form $a R_jR_k^{-1}$ with $a\ne0$. All are invertible and all closed products are scalar, contradicting either alternative. This proves the criterion.

It is enough in this proof to cite Proposition 7.1. The separate theorem in the main proof is self-contained, including its rank argument.

## 2. An arbitrarily dense part of the graph

Here is a direct corollary. Take a root $v$ and two additional vertices $a,b$. In $B$, row $a$ has exactly two off-diagonal blocks $B_{av}, B_{ab}$, and row $b$ has exactly $B_{bv}, B_{ba}$. Require these four blocks, $B_{va}, B_{vb}$ and every $B_{vi}$ for $i$ outside the triple to be invertible. Suppose

$$
B_{av}^{-1} B_{ab} B_{bv}
$$

is nonscalar. No condition on the other rows outside the triple is needed. Indeed each start inside the triple sees both other vertices at distance one. Any start outside reaches $v$ directly and reaches $a,b$ by unique shortest paths through $v$. The walk $v\to b\to a\to v$ uses the last step backwards along the arrow $v\to a$. The criterion applies with $M=B$.

The space $V$ still has to generate the full algebra. The subgraph on the root and all outside vertices may be complete. In the adjugate-symmetric case this corollary allows the skew nullity on that subgraph to grow without bound.

## 3. Explicit generating examples for all even sizes at least ten

Label the vertices $0,\ldots,m-1$ with $\lambda_i=i$ and $m\ge5$. Put

$$
Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix},
\qquad X=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$

Start with a star of identity blocks in both directions at vertex $0$ and zero diagonal. On a listed additional edge $j<k$ set $B_{jk}$ as specified and $B_{kj}=\operatorname{adj}(B_{jk})$. All unlisted blocks are zero.

* **Two triangles** (code 0). Set $B_{12}=Z$, $B_{34}=X$.
* **Four-vertex core** (code 4). Set $B_{12}=Z$, $B_{13}=X$, $B_{23}=I_2$.
* **Five-vertex core** (code 5). Complete the graph on $0,\ldots,4$ using identity blocks except $B_{12}=Z$, $B_{13}=X$ and their prescribed reverses.

In each case the $Q_j$ belong to the generated algebra. Sandwiching $B$ between these projectors gives all identity links of the star. Multiplication gives identity links between every pair of vertices. The additional edges transported to block 0 then give $Z,X$ there. Since $I_2,X,Z,XZ$ span $M_2$, we obtain every matrix in every block. This argument establishes generation without any length assumption.

All links are invertible. A pair of nonadjacent vertices has a unique shortest path via the center. In case 0, deleting the vertices of degree one or two leaves at most one. In cases 4 and 5 deletion of the leaves leaves exactly a complete graph of order 4 or 5. The skew dimensions are $0,1,3$, respectively. Thus the main theorem covers 0 and 4, including the exact endpoint of its nullity assumption. Case 5 exhibits a limitation of that test. It is not a counterexample to Paz's bound.

To realize Section 2 with a large complete core, start with case 0, keep $v=0$, $a=1$, $b=2$ and complete the subgraph on $0,3,4,\ldots,m-1$ by identity blocks wherever missing. Generation still follows by transport along the star. The indicated product is $Z$. One may even replace the reverse $B_{21}$ by $I_2$, dropping the displayed adjugate symmetry without affecting the generation argument or the criterion.

## 4. Why a single spectral branch cannot suffice on every dense graph

Here is a limitation of the argument in Section 3 of the main proof. There are generating pairs for which a particular full-support spectral projector $P$ passes **all** the line constraints $Q_j L_2 P=\mathbb C Q_jP$. Thus one must use more information than that single branch in general.

Take $m\ge6$ and the integer labels above. Choose nonzero skew solutions $H,K$ of the two scalar moment equations supported respectively on the complete subgraphs on $\{0,1,2,3\}$ and $\{0,1,2,4\}$, extending by zero. Existence follows from the complete-graph dimension formula. Each has all six edges nonzero, since removing one edge permits deletion down to two vertices. Choose $L$ equal to the ordinary graph Laplacian of the path in label order plus $mI_m-\mathbf1\mathbf1^{\mathsf T}$. Its spectrum is simple. The path Laplacian is real symmetric tridiagonal with nonzero subdiagonal, so an eigenvector is determined by its first entry. Its kernel consists of constants, and the added term shifts every other eigenvalue up by $m$.

For a sufficiently small nonzero scalar $s$ put

$$
B=L\otimes I_2+s(H\otimes Z+K\otimes X).
$$

This has the adjugate symmetry. For small $s$ the $m$ separated double eigenvalues persist by Section 2 of the main proof and root continuity. The zero eigenspace has frame $R=\mathbf1\otimes I_2$, since $BR=0$. Take its spectral projector $P$. Every row of $R,AR,A^2R$ is scalar, and $BAR=(L\lambda)\otimes I_2$ by the other moment equation. The remaining words of length at most two ending in $B$ kill $R$. This proves the line constraints on this branch.

Nevertheless vertex 5 has only nonzero scalar off-diagonal blocks connecting it to all other vertices. As before, we therefore have all identity links. The blocks on edges $03$ and $04$ yield $Z$ and $X$ after scalar subtraction and rescaling. This proves full generation. There is no claim here that a trace annihilator really exists. The example obstructs the one-branch argument, not the conjecture.

## 5. What the computations check

[check.py](check.py) uses rational elimination on the two moment equations and exact recursion (3) for all ordered pairs in cases 0, 4 and 5. It also checks a four-cycle where two shortest paths cancel in (3). For Section 4 it uses $m=6$, $s=1/100$, $u=(1,-2,1,0,0,0)$ and $v_b=(b-1)e_0-be_1+e_b$ for $b=3,4$, taking $uv_b^{\mathsf T}-v_bu^{\mathsf T}$ for the two stresses (columns understood). The rank of $B^6$ is ten, confirming that the zero cluster has dimension two there. The test does not check separation of every other eigenvalue at that particular parameter.

[crosscheck.py](crosscheck.py) constructs the two generators separately and computes the cumulative spans by row elimination modulo 101. New independent matrices at one level are multiplied on the left by both generators. Products of older ones have already been processed. Each full rank over this field certifies full rank over $\mathbb C$ by a nonzero integral minor. The first modular full rank is only an upper bound on the complex length. The routine packs nonnegative digits for elimination. The asserted digit bound prevents carries, and the pivot is zero modulo 101 when its digit is discarded. See [checks.txt](checks.txt) for the outputs. Codes 6 and 7 refer respectively to the completed outside subgraph of Section 3 and the version with the modified reverse block. The proofs for unbounded sizes use neither computation.
