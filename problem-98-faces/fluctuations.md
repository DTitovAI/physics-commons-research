# Local coherence and fluctuations of the number of occupied face pairs

Use the definitions and the second positive operator in the [main proof](README.md). Put $G=63/100$, $h=9/100$, $\eta=9/25000$, and $\mu=\langle D\rangle$. All energy differences are in units of $J$. Both estimates concern the original Hamiltonian at the two target couplings.

## A local test for any state

At a dimer $j$, let $a,b$ be the two source dimers whose directed triangles end at the two different spins of $j$. Each physical site is a tip exactly once. Write $P_j=I-Q_j$. The part of the Hamiltonian that creates a triplet at $j$ is
$$
R_j=\frac{G}{2}(T_a-T_b)\cdot(\mathbf S_{j,1}-\mathbf S_{j,2})P_j .
$$
Here $T_i$ is the total spin of dimer $i$. The difference of the two spins is odd under their interchange. The terms preserving all occupations, together with $\sum_j(R_j+R_j^*)$, exhaust $K$.

The singlet expectation of $(S_1-S_2)^\alpha(S_1-S_2)^\beta$ is $\delta_{\alpha\beta}$ by rotation invariance and the squared length three. Consequently
$$
R_j^*R_j=\frac{G^2}{4}(T_a-T_b)^2 P_j,\qquad \|R_j\|\le\sqrt{2}\,G .
$$
In fact $(T_a-T_b)^2=2T_a^2+2T_b^2-(T_a+T_b)^2\preceq8I$.

Let $k_j$ count the labeled face pairs containing $j$ whose five other dimers are all triplets. This diagonal observable uses only the other sites in the radius-one cube of dimer centres about $j$, so it commutes with $R_j$. There are at most 27 dimers in that cube even with periodic identifications. Write $R_{jk}=\mathbf 1_{k_j=k}R_j$. Then $[M,R_{jk}]=kR_{jk}$, and the certified operator $K_{1/2}$ satisfies
$$
K_{1/2}-K=-\sum_{j,k\ge1}(1-2^{-k})(R_{jk}+R_{jk}^*).
$$

There is a test using a local density matrix $\sigma_j$ on just that cube. Write $\Pi_{jk}=\mathbf 1_{k_j=k}$ and define
$$
C_j=\sum_{k=1}^{48}\|P_j\Pi_{jk}\sigma_j\Pi_{jk}Q_j\|_1 .
$$
The norm is the sum of singular values. Thus $C_j$ measures singlet–triplet coherence at a position that can complete a pair of occupied faces. No coherence between different values of the environment count is used. By trace duality,
$$
\eta\mu-\langle K\rangle\le\langle K_{1/2}-K\rangle
\le 2\sqrt{2}\,G\sum_j C_j.
$$
In particular **every lower-energy state** satisfies
$$
\sum_j C_j>\frac{\mu}{3500\sqrt{2}} .
$$

Let $S$ and $T$ be the mean numbers of singlets and triplets, respectively, at sites with $k_j>0$. They count positions, without multiplicity. For each $j,k$ the trace norm of the off-diagonal block is at most the geometric mean of the two diagonal traces. Factor $\sigma_j=\sqrt{\sigma_j}\sqrt{\sigma_j}$ and use the Hilbert–Schmidt inequality. Summation by Cauchy–Schwarz gives
$$
ST\ge\left(\sum_j C_j\right)^2>\mu^2/24500000.
$$
Since $T\le\mu$, also $S>\mu/24500000$. This requires some patterns with a missing sixth triplet as well as some with a complete pair. The two types need not occur together in the same measurement.

## Fluctuations in a hypothetical competing ground space

For a second consequence, suppose the lowest eigenvalue $e$ of $K$ is negative, or that it is zero with other ground states besides the dimer product. Take the normalized projection $\omega$ on the lowest eigenspace, omitting the dimer product in the zero case. Write $\mu=\operatorname{Tr}(\omega D)>0$ in this subsection. Let $\delta$ be the distance from $e$ to the next strictly higher eigenvalue of $K$. Then
$$
\boxed{\quad \operatorname{Var}_\omega(M)
\ \ge\ \frac{\delta(\eta\mu-e)^2}{308000\,\mu}\quad } .
$$
For a nondegenerate competitor this is the variance in that state. In the degenerate case the statement uses the indicated uniform mixture. In particular a competing phase with a uniform spectral gap and positive triplet density would have variance at least proportional to the volume. This conclusion does not assume that such a phase exists.

Define the Hermitian observable
$$
X=\sum_i X_i,\qquad
X_i=i_{\rm imag}\sum_{k=1}^{48}\frac{1-2^{-k}}{k}(R_{ik}-R_{ik}^*),
\qquad i_{\rm imag}=\sqrt{-1}.
$$
Each $X_i$ has norm at most $G/\sqrt2$. Indeed the $k$ sectors are orthogonal, the coefficient is at most $1/2$, and the norm of the Hermitian off-diagonal matrix equals the norm of its rectangular block. The commutator obeys
$$
i_{\rm imag}[M,X]=K_{1/2}-K .
$$
Let $P$ be the support projection of $\omega$. In the trace the commutator of $PMP$ and $PXP$ cancels. By Cauchy–Schwarz, with brackets in $\omega$,
$$
(\eta\mu-e)^2\le 4\langle M(I-P)M\rangle\langle X(I-P)X\rangle
\le 4\operatorname{Var}_\omega(M)\,\frac{\langle X(K-e)X\rangle}{\delta}.
$$
In the zero case the omitted dimer vector contributes nothing since $X$ annihilates it. It remains to prove a bound proportional to $\mu$ on the last numerator.

Write $K=\sum_l H_l$, grouping $Q_l$, the two planar triangles sourced at $l$, and the upward vertical bond at $l$. Then $H_l=Q_lH_l Q_l$ and $\|H_l\|\le 1+2G+2h$. The triangle eigenvalues are $-1,0,1/2$ and the vertical exchange has norm at most two. Every $H_l$ and $X_i$ is supported in the respective radius-one cube. Set $U_i=Q_a+Q_b$ for the two sources into $i$. Both $X_i$ and its adjoint vanish if these sources are singlets. The commutator $[H_l,X_j]$ vanishes on the common kernel of $U_j$ and $Q_l$, with the same property for its adjoint. Those kernel projections commute. For any state, Cauchy–Schwarz therefore gives
$$
\frac12|\langle [X_i,[H_l,X_j]]\rangle|
\le G^2(1+2G+2h)\sqrt{\langle U_i\rangle\langle U_j+Q_l\rangle}.
$$
The prefactor is less than one. To see the factor explicitly, bound the two terms of the outer commutator using $\|X_i\|$ and $2\|H_l\|\|X_j\|$ on the corresponding nonvacuum supports.

For a nonzero term, $l$ lies within distance two of $j$ in the periodic sup metric. Also $i$ lies within two of $l$ or $j$. The distance is taken in dimer coordinates with the actual period lattice, allowing sheared identifications. A radius-two ball has at most $5^3=125$ sites. For any **fixed one** of the three indices there are at most $125\cdot250$ choices for the other two. For fixed $i$ first choose which of $l,j$ is within two, then choose that index, then the other one. Since $\sum_i U_i=2D$, Cauchy–Schwarz over the triples gives
$$
\langle X(K-e)X\rangle
=\tfrac12\langle [X,[K,X]]\rangle
\le 125\cdot250\sqrt{6}\,\mu<77000\,\mu .
$$
This proves the stated bound. The numerical constant is deliberately conservative. [Arithmetic and finite geometry checks](checks.py)
