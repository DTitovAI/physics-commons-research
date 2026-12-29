# Separability of well-conditioned sign-invariant PPT operators on two qutrits

20 December 2026. All norms without subscripts on vectors are Euclidean. We use the unnormalised separable cone and partial transpose on the second system.

**Theorem 1.** Let $S$ act on two complex qutrits. Suppose $S$ is invariant, in some local bases, under $D\otimes D$ for every diagonal sign matrix $D$. Suppose for some $s>0$
$$
 s I\preceq S\preceq (1+\sqrt{2})s I .
$$
Then $S$ is separable if and only if $S^\Gamma\succeq0$. There are no multiplicity or trace conditions and absolute PPT is not required.

Scale $s$ to one. The character spaces are the central space spanned by $|ii\rangle$, and for each $i<j$ the plane spanned by $|ij\rangle,|ji\rangle$. Write
$$
 d_i=S_{ii,ii},\quad a_{ij}=S_{ij,ij}\ (i\ne j),\quad
 B_{ij}=S_{ii,jj},\quad C_{ij}=S_{ij,ji}.
$$
Thus $B,C$ have the common diagonal $d_i$. Partial transpose interchanges them. Put $e=1/\sqrt2$. The hypothesis gives $I\le B\le (1+2e)I$, $|C_{ij}|\le e$ for $i\ne j$, and $a_{ij}\ge 1$. The bound on the off-diagonal follows by subtracting the spectral midpoint. We assume PPT, hence $C\ge0$ and $a_{ij}a_{ji}\ge\max(|B_{ij}|,|C_{ij}|)^2$.

## 1. At least one central coherence is as large as its exchange coherence

Write $m_{ij}=\max(|B_{ij}|,|C_{ij}|)$ for distinct indices. Let $M$ have diagonal $d_i$ and off-diagonal $-m_{ij}$. If $M\ge0$ then $S$ is separable. Here is the comparison construction used earlier in [issue 430](https://github.com/OpenRSI-Foundation/physics-commons/issues/430). Choose a positive vector $u$ with $Mu\ge0$ entrywise by taking a lowest eigenvector on each connected component of the nonzero edges. This follows from Perron–Frobenius applied to a scalar identity minus the component. Assign $m_{ij}u_j/u_i$ and $m_{ij}u_i/u_j$ of the two central populations to the pair $ij$. Their product is $m_{ij}^2$. Use the entire pair of populations $a_{ij},a_{ji}$ and both coherences there. These two-qubit operators and their partial transposes are positive by the two-by-two tests. They are separable by the two-qubit PPT criterion. Remaining central populations are nonnegative product terms.

It suffices to test $x^T M x$ on nonnegative unit vectors, because replacing coordinates by absolute values cannot increase this form. Choose a maximizing type of coherence on each edge, with at least one central choice, and choose phases for Hermitian $H$ so that $\operatorname{Tr}(SH)=x^T Mx$. Its diagonal is $x_i^2$ on $ii$ and zero elsewhere. Each edge supplies one conjugate pair of entries of modulus $x_ix_j$ in the chosen positions, attaining $-2m_{ij}x_ix_j$ in the trace. Then $\operatorname{Tr}H=\operatorname{Tr}H^2=1$. The sum of the absolute values of the negative eigenvalues is at most $1/\sqrt2$.

* With just one central edge, say $12$, the central block is positive and the negative mass is $(x_1+x_2)x_3\le1/\sqrt2$.
* With two, put $z=x_i x_j$ on the exchange edge. The central block has at most one negative eigenvalue by interlacing with a positive two-by-two principal submatrix. Its trace is one and squared norm $1-2z^2$. A negative eigenvalue $-y$ requires $y^2+(1+y)^2/2\le1-2z^2$. Thus the total negative mass is at most $z+(\sqrt{4-12z^2}-1)/3\le(\sqrt7-1)/3$ by Cauchy–Schwarz.
* With three, the same argument at $z=0$ gives $1/3$, since every central two-by-two principal submatrix is positive.

Since $0\le S-I\le\sqrt2 I$, the trace is nonnegative. This part of the comparison uses arbitrary positive contractions in place of the projector in issue 430.

## 2. All exchange coherences dominate

This is where the comparison matrix can fail. We give a different construction which uses complex phases on all three levels. We first recall the product-vector calculation. Given vectors $b,c$ with $|b_i|=|c_i|$ for every $i$, choose $x_i,y_i$ such that $x_iy_i=b_i$, $x_i\bar y_i=c_i$, $|x_i|=|y_i|=\sqrt{|b_i|}$. Halve the sum and difference of their phases, using zero at a zero coordinate. Sign-averaging the product projector onto $x\otimes y$ supplies $bb^*,cc^*$ on the two matrices and $|c_i c_j|$ to each of $a_{ij},a_{ji}$. The vectors need not be normalized. Convex mixtures of the phases can keep $cc^*$ fixed.

Choose a pivot $k$ and denote the other indices by $i,j$. Let $c=C_{\cdot k}/\sqrt{d_k}$. Take $b_k=\sqrt{d_k}$ and independent $b_i,b_j$ with $|b_l|=|c_l|$ and $\mathbb E b_l=B_{lk}/\sqrt{d_k}$. These are possible by dominance. Two antipodal phases with appropriate probabilities suffice, including deterministic and zero cases. The product calculation gives all coherence entries incident to $k$ on both matrices. On the opposite edge it gives $B_{ik}B_{kj}/d_k$ and $C_{ik}C_{kj}/d_k$. The populations spent there are both
$$
 p=|C_{ik}C_{kj}|/d_k.
$$

The two residual off-diagonals $B'_{ij},C'_{ij}$ are Schur-complement entries. The remaining common diagonals are $q_l=d_l-|C_{lk}|^2/d_k$ for $l=i,j$. We must check that both residual entries fit these **same** diagonals. The Schur complement of $C$ gives $|C'_{ij}|\le\sqrt{q_iq_j}$. The Schur complement of $B$ lies between $I$ and $(1+\sqrt2)I$, by minimizing its quadratic form over the pivot coordinate and also testing zero there. Hence $|B'_{ij}|\le e$. For the fit use its lower bound by $I$ as well. Its diagonal entries are at most $d_l$, hence
$$
 |B'_{ij}|^2\le(d_i-1)(d_j-1)\le q_iq_j,
 \qquad q_l\ge d_l-e^2\ge d_l-1.
$$
This prevents any loss from matching the diagonals of the two different Schur complements.

With $h=\max(|B'_{ij}|,|C'_{ij}|)\le\sqrt{q_iq_j}$, assign diagonals $q_i,h^2/q_i$ on $i,j$ when $q_i>0$. Independent relative phases on $b,c$ with the square roots of these diagonals as moduli realize the two residuals with common cost $h$ in each direction. If $h=0$ only diagonal terms are needed. Complete the unused diagonals by product projectors.

Average these constructions over three possible pivots. For a given edge $ij$ write $v=|C_{ij}|$. Two pivots charge exactly $v$ each. The third charges at most $p+\max(e,v+p)$, with $p\le e^2=1/2$. The mean is at most
$$
 \max\left\{v+\tfrac13,\ (2v+e+1/2)/3\right\}.
$$
The second term is at most $e+1/6<1$. Both directed populations are at least $1+v^2/\sqrt2$, by the principal minor of $S-I$ and the upper bound on the other diagonal. This dominates the first term, since $1+v^2/\sqrt2-v-1/3\ge 2/3-\sqrt2/4$. The unused amounts are nonnegative and can be supplied by the diagonal product projectors. The reverse implication follows by partial transposition of product terms.
