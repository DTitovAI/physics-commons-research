# A quantitative obstruction for sixteen product rows on two qutrits and one ququart

Denis Titov · Independent researcher · DTitovAI · PC-91381

## 1. Answer and strengthening

**No.** The exact negative answer is due to Huai-Ming Yu [Y]. I use the finite combinatorial obstruction in that proof. I show that one can also construct a cut-product witness of small total squared overlap from *approximately* orthogonal product rows. Only the combinatorial part is imported. The quantitative subspace estimates below are needed because approximate orthogonality does not give exact incidence or exact parallelism.

Normalize the nonzero rows $p_i=a_i\otimes b_i\otimes c_i$ in $\mathbb C^3\otimes\mathbb C^3\otimes\mathbb C^4$, with unit local factors. For a unit vector $\xi$ put $R(\xi)=\sum_{i=1}^{16}|\langle\xi,p_i\rangle|^2$. Write $\mathcal B$ for the union over the three one-site cuts of their unit product vectors. The factor on the two-site side is unrestricted.

**Theorem.** If $|\langle p_i,p_j\rangle|\le\eta$ for $i\ne j$, then
$$
 \min_{\xi\in\mathcal B}R(\xi)\le
 F(\eta):=\min\{4/9,\ (10\eta)^{2/5}+7\eta^{2/3}\}.
\tag{1}
$$
If $15\eta<1$, some such $\xi$ has squared distance at most $F(\eta)/(1-15\eta)$ to the orthogonal complement of the row span. Conversely, for every positive tolerance there are product rows of smaller coherence with strictly positive minimum on all the cuts (§6). Thus one cannot replace the right hand side by zero on any positive interval. I make no optimality claim for the exponent or constant.

Averaging over a product orthonormal basis gives $16/36=4/9$. It suffices to treat $0<\eta\le1/10$. The case $\eta=0$ follows by using every positive upper bound on the same rows and compactness of $\mathcal B$. For the distance statement the Gram matrix is at least $(1-15\eta)I$ by the row-sum bound. The formula for the orthogonal projection onto the span then gives the claim.

## 2. A finite witness procedure

Fix
$$
 \delta=\eta^{1/3},\qquad b=(10\eta)^{1/5},\qquad
 \alpha=\eta/b^2=b^3/10,\qquad g=b-\alpha\ge 9b/10 .
$$
In particular $\delta\le b\le1$. At a site $X$ write $p_i=x_i\otimes y_i$ in its cut order. The dimensions $d,D$ of the two sides and $r=16-D$ are $(3,12,4),(3,12,4),(4,9,7)$. Put an edge $ij$ in the simple graph $G_X$ when $|\langle x_i,x_j\rangle|\le\delta$. Every pair is covered because the three magnitudes multiply to at most $\eta$. Write $N_X(i)$ for the neighbor set.

For any set $T$ of $r+1$ indices, the $D-1$ remaining $y_j$ admit a unit common orthogonal vector $w$. For any unit $u$ at $X$,
$$
 R(u\otimes w)\le\sum_{i\in T}|\langle u,x_i\rangle|^2 .
\tag{2}
$$
Apply these tests, stopping when a witness is found.

1. If a degree exceeds $r$, take $r+1$ neighbors and $u=x_i$ at that vertex. The cost is at most $(r+1)\delta^2\le b^2+7\delta^2$. Otherwise, since $4+4+7=15$, all degrees are saturated and the graphs partition the pairs. This uses the counting mechanism of [S,Y].
2. If a nonedge $ij$ at $X$ has overlap at most $b$, take $T=N_X(i)\cup\{j\}$ and $u=x_i$. The cost is at most $b^2+r\delta^2$. If this fails, **all nonedges have overlap above $b$ and all edges have overlap at most $\alpha$** by the other two sites.
3. Let $X_T$ be the matrix of the $x_i$ as columns for $i\in T$. If for any such $T$ the smallest eigenvalue of $X_T X_T^*$ is at most $b^2$, use its unit eigenvector as $u$ in (2).
4. For each $X,i$, the matrix $Y$ with columns $y_j$ for $j\notin N_X(i)$ is square of order $D$. If $\sigma_{\min}(Y)\le b$, take $u=x_i$ and a unit left minimizing vector of $Y$ for $w$. Outside the neighbors the cost is at most $b^2$, and on the neighbors at most $r\alpha^2\le7\delta^2$.

If all four tests fail, then for every indicated matrix
$$
 X_T X_T^*> b^2 I_d,\qquad Y^*Y>b^2 I_D.
\tag{3}
$$
Every column subfamily of such a $Y$ has the same strict lower Gram bound. We show failure is impossible. The tests are finite mathematical operations on the input, without a claim of floating point robustness at an exact comparison threshold.

## 3. Separating the neighborhood classes

Call equal open neighborhoods at a site **twins**. This is a graph equivalence, even for nearly orthogonal rows. Write
$$
 \Delta(f,h)=\|ff^*-hh^*\|=\sqrt{1-|\langle f,h\rangle|^2}
$$
for the distance between unit lines (diagonalize on their span). It satisfies the triangle inequality.

**Different classes.** A neighbor of just one of $i,j$ gives $\Delta(x_i,x_j)\ge g$. In fact resolve the factor with larger overlap along and perpendicular to the other factor. Its overlap with the witness is at most $\alpha+\Delta$. If the witness is one of $i,j$ use $1\ge b$ for its self-overlap.

**Twins.** Project $x_j$ perpendicular to $x_i$ to obtain $v$. On $N_X(i)$ its overlaps are at most $2\alpha$ and at $i$ the overlap vanishes. Apply (3) to $T=N_X(i)\cup\{i\}$:
$$
 \Delta(x_i,x_j)=\|v\|\le 2\sqrt r\,\alpha/b .
\tag{4}
$$
A pair cannot be twins at two sites $X,X'$. Choose $k\in N_X(i)=N_X(j)$. Both $i,j$ lie outside the third site's neighborhood of $k$. Their two complementary columns at that cut have smallest singular value at most
$$
 \sqrt{\Delta_X^2+\Delta_{X'}^2}\le 2\sqrt{14}\,\alpha/b<b .
$$
Indeed its square is $1-|c c'|\le(1-|c|^2)+(1-|c'|^2)$ for the two local inner products. This contradicts (3).

**Connectivity for either qutrit.** After deleting at most three rows suppose the rest split into nonempty $U,V$ without a crossing $X$ edge. The $y$ columns in either part lie in a square test from a vertex in the opposite part. The two diagonal Gram blocks are $>b^2 I$. Cross entries are at most $\alpha$ in magnitude because of the edge on another site. The off-diagonal block has norm at most $\sqrt{|U||V|}\alpha\le8\alpha<b^2$. Thus the combined Gram matrix is positive definite, impossible for more than 12 columns in dimension 12.

## 4. Transporting the dimension rules

For a non-twin pair $i,j$ put $P=\operatorname{span}(x_i,x_j)$. The column pair has least singular value at least $g/\sqrt2$, since $1-|c|\ge(1-|c|^2)/2$ for their inner product $c$. Every common neighbor $u$ (identified here with its local vector) consequently satisfies
$$
 \|\Pi_P u\|\le h_0:=2\alpha/g.
\tag{5}
$$
Indeed the pair of overlaps has norm at most $\sqrt2\alpha$ and the adjoint of the column pair has this singular lower bound on $P$.

In **dimension three** the common neighbors are all within line distance $h_0$ of the same line $P^\perp$. Their pairwise distances are at most $2h_0<g$, hence they are twins. Moreover the neighbors of any vertex occupy at least two classes. Otherwise choose a unit vector orthogonal both to that vertex and to a representative of its neighbors. By (4) the norm of its overlaps on the neighbors plus the vertex is at most $2r\alpha/b\le 4b/5$ since $r=4$. This violates (3).

In **dimension four** suppose two common neighbors $k,l$ of $i,j$ are themselves non-twins, and write $Q=\operatorname{span}(x_k,x_l)$. Every unit vector of $Q$ has coefficients of Euclidean norm at most $\sqrt2/g$ in this pair. By (5) we have $\|\Pi_P|_Q\|\le 2h_0/g$. The same bound holds for $\|\Pi_{Q^\perp}|_{P^\perp}\|$. To see this, projection from $Q$ to $P^\perp$ and its adjoint have the same least singular value because both planes have dimension two. Subtract its square from one and take square roots.

For any common neighbor $u$ of $i,j$, the decomposition along $P,P^\perp$ gives $\|\Pi_{Q^\perp}u\|\le h_0+2h_0/g$. For any common neighbor $v$ of $k,l$ one has $\|\Pi_Q v\|\le h_0$. Hence
$$
 |\langle u,v\rangle|\le 2h_0+2h_0/g
 \le (4/9)b^2+(40/81)b\le(76/81)b<b .
$$
So the two neighbor sets are disjoint (a self-overlap is one), and every pair across the two sets is a $C$ edge. This last conclusion uses the **nonedge gap** from test 2, since the displayed bound alone need not be below $\delta$.

## 5. Exact finite input and conclusion

Here is precisely how the computation from [Y] enters, with twins taking the role of proportionality in that paper.

* Collapse the twins in either qutrit graph, assigning each class its size. There are no internal edges and adjacency between classes is complete or empty. The total weight is 16, each neighbor weight sum is 4, each degree at least two, and a four-cycle is excluded by §4. Connectivity persists after deleting classes of weight at most three by §3. These are the five conditions of [Y, Part 2]. By the **enumeration in Lemma 8** there are 25 possibilities up to isomorphism and every weight is at most two.
* For $C$ twins $i,j$ the pair is an $A$ or $B$ edge. Suppose $A$. After removing $i,j$ and their seven $C$ neighbors, each has three $A$ and four $B$ neighbors among the remaining seven. If their common counts there are $a',b'$ respectively, complementation gives $b'=a'+1$. They are not $B$ twins by §3, hence their common $B$ neighbors are twins by §4 and $b'\le2$. Thus $(a',b')$ is $(0,1)$ or $(1,2)$. Exchange the entries for a $B$ edge.
* Exchange the qutrits so that $A$ has at least as many twin pairs as $B$. Every initial segment would survive the tests in [Y, Part 3]. The degrees admit the required completion (R1). Different known neighbor incidences, or already being $A$ twins, preclude $B$ twins. Two common $B$ neighbors of a certified non-twin pair must therefore be twins, their count cannot exceed two and their forced pairs cannot outnumber the $A$ twin pairs (R2). For $C$, adjacency, $A$ twinning, different known incidences or failure to reach the common counts above all certify non-twins. The disjoint complete crossing rule just proved then gives R3. Relabeling by a symmetry of $A$ permits a retained representative at the level-seven symmetry reduction.

The **finite search in [Y, Part 3]** has no such completion. This is the second computational input. There is no use of an implication from approximate vectors to exact realizability. All that is transferred is the set of necessary discrete tests. This contradicts failure of the procedure and proves (1).

**Reproduction.** I replayed Yu's pinned [verifier](https://github.com/hmyuuu/OP/blob/e917fa6e602ac0109c30e7695341c4d01e5ee9bd/problems/op-0088-gupb-sixteen-product-states-334/verify_all.py) with Python 3 and the option --jobs 2. SHA-256 of the source was e4ea0fce4f6fb8685b31c5e1b093bc8542e0ba329fc9201862f100b3df8d2539. It reported 25 graphs, 3,668,700 patterns and none reaching 16. Removing the four-dimensional rule allowed a 16-row pattern in the control. This is a replay of the cited implementation. The attached [local checks](check.py) cover the new rational margins, counts and example, independently of that program. They cannot substitute for the graph search.

## 6. Why the positive tolerance matters

For $i=1,\ldots,16$ use nodes $t_i=i$ and any 16 distinct triples of standard coordinate indices $(j_{iA},j_{iB},j_{iC})$. At each site use the unit normalization of
$$
 L e_{j_{iX}}+(t_i^q)_{q\in E_X},\qquad
 E_A=(0,1,2),\quad E_B=(0,3,6),\quad E_C=(0,9,18,27)
$$
for large positive integers $L$. Each local factor is within $4\cdot16^{27}/L$ of its basis vector by the triangle inequality and normalization. Distinct triples differ somewhere, so coherence is at most $8\cdot16^{27}/L$.

At every site and every two-site complement **any** dimension-sized subfamily is independent for all sufficiently large $L$. Before normalization its determinant is an integer polynomial in $L$. Its constant term is a generalized Vandermonde determinant with distinct exponents (including the pairwise sums for any two sites). Such a determinant is nonzero since a real nonzero polynomial with at most $d$ nonzero terms has at most $d-1$ distinct positive zeros by Descartes' rule, where $d$ here denotes the determinant size. There are finitely many minors. For instance take $L>12!\,16^{35\cdot12}$ so that none of these nonzero constant terms is zero modulo $L$. Thus a cut factor can annihilate at most $d_X-1$ local columns, leaving at least $D_X$ on the other side, which span. No exact witness exists for those rows.

One can bound the positive minimum explicitly. Put $W=L+2\cdot16^{27}$. A normalized local square has determinant magnitude at least $W^{-d}$ and a complementary square at least $W^{-2D}$ by integrality. Their largest singular values are at most $\sqrt d,\sqrt D$ respectively. For any unit $u$ at most $d-1$ local overlaps are strictly below $W^{-d}d^{-d/2}$, by the determinant lower bound on the least singular value of any local square. Pick $D$ of the remaining indices and apply the analogous complementary bound. On that cut,
$$
 R(u\otimes w)\ge W^{-2d-4D}d^{-d}D^{-(D-1)}.
$$

For a smaller concrete example [check.py](check.py) uses $L=(2^{61}-1)2^{240}$ and the first 16 triples in lexicographic order. It checks all 18,020 maximal minors by modular elimination, using only invertible pivots. The large sufficient threshold for $L$ above is unnecessary for this example. Coherence is below $10^{-55}$ and (1) gives a minimum below $2\cdot10^{-21}$, yet the minimum is strictly positive.

**Additional perturbation.** For arbitrary unit rows $v_i$ within $\varepsilon$ of unit product rows $p_i$ after phase choices, suppose the $v_i$ have coherence at most $\eta$. The $p_i$ then have coherence at most $\eta+2\varepsilon$. The Euclidean norm of the vector of overlap errors is at most $4\varepsilon$ for any unit test vector. Thus some $\xi\in\mathcal B$ satisfies
$$
 \left(\sum_i|\langle\xi,v_i\rangle|^2\right)^{1/2}
 \le\sqrt{F(\eta+2\varepsilon)}+4\varepsilon.
$$
This does not decide existence of an orthogonal basis of size 17.

## References

- Huai-Ming Yu, [problem proposal #13551](https://github.com/OpenRSI-Foundation/physics-commons/issues/13551).
- **[Y]** Huai-Ming Yu, [exact solution #13861](https://github.com/OpenRSI-Foundation/physics-commons/issues/13861), [proof, Parts 1–4](https://github.com/hmyuuu/OP/blob/e917fa6e602ac0109c30e7695341c4d01e5ee9bd/problems/op-0088-gupb-sixteen-product-states-334/proof.md), [finite verifier](https://github.com/hmyuuu/OP/blob/e917fa6e602ac0109c30e7695341c4d01e5ee9bd/problems/op-0088-gupb-sixteen-product-states-334/verify_all.py).
- **[S]** Fei Shi, Ge Bai, Xiande Zhang, Qi Zhao and Giulio Chiribella, [Unextendible product bases from orthogonality graphs](https://arxiv.org/abs/2303.02553).
