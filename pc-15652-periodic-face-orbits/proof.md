# A finite set of contact indices for every face of the periodic packing polyhedron

## 1. Statement

Fix positive integers $d,m$ and $\lambda>0$. Put $p=m-1$, $e_0=0$, and let $e_1,\ldots,e_p$ be the coordinate vectors in $\mathbb R^p$. Write $L=\{e_i-e_j:0\le i,j<m\}$ and $J[k]=k^tJk$. Let
$$
{\cal R}(\lambda)=\{J\in{\rm Sym}_{d+p}(\mathbb R):J[(n,l)]\ge\lambda,\quad
 n\in\mathbb Z^d,\ l\in L,\ (n,l)\ne0\}.
$$
This is the ambient polyhedron of [Andreanov and Kallus, Sections 2.3–2.4](https://arxiv.org/abs/1704.08156). The group in their question includes the maps
$$
J\longmapsto T^tJT,\qquad T=\begin{pmatrix}U&V\\0&I_p\end{pmatrix},
\quad U\in{\rm GL}_d(\mathbb Z),\quad V\in\mathbb Z^{d\times p}.
$$
They preserve the admissible indices bijectively. Only this subgroup is needed.

**Theorem.** Write
$$
 B_d=1+\left\lceil\sqrt{3^{d-1}}\right\rceil,\qquad
 M=(2B_d+1)^d(1+m(m-1))-1,\qquad D=(d+p)(d+p+1)/2 .
$$
Every nonempty face has a representative given by intersecting the polyhedron with at most $D$ contact hyperplanes, all with $\|n\|_\infty\le B_d$. The number of face orbits including the empty face is at most
$$
 1+\sum_{s=0}^{\min(D,M)}{M\choose s}.
$$
In particular at most $\binom MD$ vertex orbits occur. At $\lambda=1$ a finite list of rational vertices meeting every orbit can be obtained by exact finite tests. Multiplication by $\lambda$ gives the general list.

## 2. The leading form and a basis estimate

Write the blocks of $J$ as $Q,P,P^t,S$ with $Q$ of size $d$. Then $Q[n]\ge\lambda$ for nonzero integer $n$. Testing rational directions by homogeneity and using continuity gives $Q\ge0$. If $Qv=0$ for a nonzero real $v$, normalize $\|v\|_\infty=1$. For integer $K>1$ two among $0,v,\ldots,K^d v$ have fractional parts in the same half-open cube of side $1/K$ of the unit cube partition. Thus $qv=n+\delta$ with $1\le q\le K^d$, $\|\delta\|_\infty<1/K$ and $n\ne0$. This gives $Q[n]=Q[\delta]\to0$, impossible. Hence $Q$ is positive definite.

Use its inner product on the lattice. We include the elementary reduction argument to specify the constants. There is a basis $b_i$ whose mutually orthogonal Gram–Schmidt vectors $b_i^*$ have lengths $h_i$ and for which
$$
 b_j=b_j^*+\sum_{i<j}\mu_{ji}b_i^*,\qquad
 |\mu_{ji}|\le\tfrac12,\qquad h_{i+1}^2\ge\tfrac34h_i^2,
$$
with $h_1$ the shortest nonzero length. Indeed, given a prefix of a lattice basis, the orthogonal projection away from its span is a lattice in the complement, since a basis completion projects to a real basis there. Choose a shortest nonzero projected vector. It is primitive, so by the integer basis extension property (or Bézout applied successively to its coordinates) it extends to a basis there. Lift that basis, retaining the prefix. Reduce the new vector by subtracting multiples of the prefix in descending order to achieve the stated coefficient bounds. Its orthogonal component is unchanged. Repeating constructs the basis. Projecting $b_{i+1}$ away from the first $i-1$ vectors gives a nonzero projected vector of squared length $h_{i+1}^2+\mu_{i+1,i}^2 h_i^2\ge h_i^2$, as required.

Change basis by $U$ accordingly and use the resulting blocks below. In particular $Q[r]$ now denotes the squared length of $\sum r_i b_i$.

## 3. One change of coordinates for all contacts

With $C=Q^{-1}P$ and $H=S-P^t Q^{-1}P$,
$$
 J[(n,l)]=Q[n+Cl]+H[l].
$$
The second term may have either sign. A further transformation with $U=I_d$ replaces $C$ by $C+V$ and leaves $H$ fixed. Shift each column into $[-1/2,1/2]^d$. This ensures $\|Cl\|_\infty\le1$ for *every* $l\in L$ at once.

Take a contact $J[(n,l)]=\lambda$. Write $r=n+Cl$ and
$$
 x=\sum_i r_i b_i=\sum_i y_i b_i^*,\qquad
 y_i=r_i+\sum_{j>i}\mu_{ji}r_j .
$$

If $l\ne0$, all indices $(n-z,l)$ with $z\in\mathbb Z^d$ are admissible. Subtracting any lattice vector from $x$ cannot decrease its norm, since $H[l]$ is fixed. For any prefix of length $i$, subtract a combination of $b_i,\ldots,b_1$ in that order so that the first $i$ orthogonal coefficients are all at most $1/2$ in absolute value. The later coefficients are unchanged. Comparison of squared lengths cancels the entire tail and gives
$$
 h_i^2 y_i^2\le\sum_{j\le i}h_j^2 y_j^2
 \le\tfrac14\sum_{j\le i}h_j^2
 \le h_i^2\left((4/3)^{i-1}-3/4\right).
$$
This prefix comparison is what keeps a very long last basis vector from spoiling the estimate in the first coordinates.

If $l=0$, subtraction to zero is forbidden. Here $x$ is a nonzero lattice vector of squared length $\lambda=h_1^2$, so $h_i^2 y_i^2\le h_1^2\le (4/3)^{i-1}h_i^2$.

Consequently $|y_i|\le A=(4/3)^{(d-1)/2}$ in both cases. Backward induction using $|r_i|\le A+\tfrac12\sum_{j>i}|r_j|$ gives $|r_i|\le A(3/2)^{d-i}$. Thus
$$
 \|n\|_\infty\le 1+A(3/2)^{d-1}=1+\sqrt{3^{d-1}}.
$$
This bounds every tight index of the transformed matrix. No bound on the entries of the original matrix, its rank beyond that of $Q$, or the aspect ratio of its cell was used.

## 4. Passing from matrices to faces

Near each feasible matrix the leading block is bounded below by $cI$ for some $c>0$, while the other entries are bounded. Since $L$ is finite, the left side of each inequality is bounded below there by $c\|n\|^2-C_1\|n\|-C_2$ with uniform constants. Thus only finitely many inequalities matter in that neighborhood.

Take any nonempty face $F$ and a relative-interior point $J$ of it. Every constraint tight at $J$ is tight throughout $F$, since each segment in $F$ from another point to $J$ can be extended in $F$ slightly past $J$. Conversely let $Y$ be feasible and satisfy all these equalities. For sufficiently small $t>0$, the point $J+t(J-Y)$ is feasible. Indeed the equalities persist and the finitely many locally relevant slack inequalities stay strict. Since $J$ lies between $Y$ and that point, $Y\in F$ by the defining property of a face. This also handles faces that were not assumed exposed.

Transform the relative-interior point as in Sections 2–3, carrying the face with it. The transformed tight indices belong to one fixed list of size $M$, even counting both signs. A maximal linearly independent subfamily of their normal matrices $kk^t$ gives the same equalities, because they all hold at a common point. This proves the face bound. At a vertex the normals must span the whole ambient space, since otherwise a small motion in either sign of a common null direction preserves feasibility by local finiteness. Conversely full span makes the feasible intersection a singleton. This proves the vertex bound.

## 5. Effectivity for vertices

At level one, solve the linear equations for each choice of $D$ independent normals from the finite list. Each candidate is rational. Discard candidates whose leading block is not positive definite. For each remaining candidate test feasibility in the *original* inequalities. In the notation of Section 3, for each of the finitely many $l$, a violation would imply
$$
 \|n+Cl\|^2 < (1-H[l])\operatorname{tr}(Q^{-1})
$$
because $Q\ge I/\operatorname{tr}(Q^{-1})$. This restricts possible violations to a bounded explicitly given box (empty if $H[l]\ge1$). Omit $(0,0)$. Thus the feasibility test is finite even for candidates which were not actually in reduced coordinates. Every survivor is a vertex by full rank. Every orbit is represented by Section 4.

If one representative per orbit is desired, the contact indices of each survivor form a finite set, obtained by the same bound with a weak inequality. They span $\mathbb R^{d+p}$ since their outer products span the symmetric matrices. Equivalence sends a basis of contact vectors to contact vectors. Test the finitely many images, checking the resulting linear map for the prescribed block form with unimodular leading block, integral shifts and an allowed translation permutation, and verifying the congruence. This also explains why a traversal keeping track of equivalent vertices has only finitely many distinct vertex types to process. The direct list needs no graph connectivity assumption.

This answers the face question of Andreanov–Kallus and gives the effective vertex conclusion in the quotient sense of [Manin and Marcolli, Section 5, Conjecture 5.1](https://arxiv.org/abs/2212.05119). These bounds are intended for finiteness. They need not make enumeration practical. Determining optimal densities or classifying all locally optimal packings for higher multiplicities is a separate problem.
