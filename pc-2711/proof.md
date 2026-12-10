# Local equivalence and distance for controlled dual-unitary gates

Denis Titov · Independent researcher · 10 December 2026

Let $d\ge3$, let $S$ swap the two $d$-level systems and let $V_1,\ldots,V_d$ be arbitrary $d$-by-$d$ unitaries. Put

$$
C(V)=\sum_{i=1}^d |i\rangle\langle i|\otimes V_i,\qquad U(V)=S C(V).
$$

The controlled-SWAP family is known. We give an exact finite local-equivalence test on its locally dressed orbit, a formula for the best Hilbert–Schmidt fit under all four local rotations and a stability bound in operator norm. The known low-Schmidt-rank structure theorems extend the equivalence decision to every gate with operator Schmidt rank at most three **after left multiplication by $S$**. The Schmidt rank of a dual-unitary gate itself is $d^2$. [Prosen, §IV.1](https://arxiv.org/abs/2105.08022) · [Foligno and Bertini, Eqs. (2)–(4)](https://arxiv.org/html/2408.16750v1) · [Cohen and Yu](https://arxiv.org/abs/1211.5201) · [Chen and Yu, Thm. 11](https://arxiv.org/abs/1407.5464)

With the project's convention $\widetilde U_{ij,kl}=U_{jl,ik}$, one has $\widetilde{U(V)}_{ij,kl}=\delta_{li}(V_i)_{jk}$, a unitary. All input/output local rotations preserve dual unitarity: reshuffling sends their four factors to local unitary factors, possibly transposed. Left multiplication by $S$ only interchanges the two output rotations in a local-equivalence test. Hence all the distance and equivalence computations for $U(V),U(W)$ can be done on $C(V),C(W)$.

## Finite equivalence test

The two gates are locally equivalent if and only if there exist a permutation $\pi$ of the control labels, unit phases $z_i$ and two target unitaries $L,R$ for which

$$
W_i=z_i\,L V_{\pi(i)} R\quad(1\le i\le d).
\tag{1}
$$

Indeed, exact equivalence can be written $(A\otimes L)C(V)=C(W)(B\otimes M)$ for four unitaries. Its $(i,j)$ control block reads $A_{ij} L V_j=B_{ij}W_i M$. The determinant of $A$ has a nonzero permutation term. Take that permutation $j=\pi(i)$. The equality of operator norms gives $|A_{ij}|=|B_{ij}|>0$ on it. Dividing these blocks gives (1) with $R=M^\dagger$. Conversely a permutation of both control bases and a diagonal phase gate implement (1). This argument includes repeated or proportional blocks.

To decide (1) with exact matrix data, test each $\pi$. Put $Y_i=W_i W_1^\dagger$ and $X_i=V_{\pi(i)}V_{\pi(1)}^\dagger$. For $i>1$ enumerate the $d$ unit roots $t_i^d=\det(Y_i)/\det(X_i)$. Set $t_1=1$. Solve the linear system on one complex $d$-by-$d$ matrix $T$

$$Y_iT=t_iTX_i\qquad(i=1,\dots,d).$$

For a basis $T_1,\ldots,T_b$ of the solution space, test whether the polynomial $\det(\sum_j x_jT_j)$ is nonzero as a polynomial. A zero-dimensional solution space fails. A nonzero polynomial has a point of nonzero value over $\mathbb C$. For such a $T$, the positive matrix $T^\dagger T$ commutes with every $X_i$, so the polar unitary $T(T^\dagger T)^{-1/2}$ still intertwines. It gives (1), since the common right rotation can be recovered from the block $i=1$. Conversely (1) supplies a unitary solution for one of the listed root choices. This is a finite algebraic decision procedure, including the determinant test, over algebraic input data.

## Exact distance in the full four-rotation orbit

Let $\Delta_F$ denote the infimum of the unnormalized Frobenius distance between the gates over independent local input and output rotations. The infima here are minima by compactness. Then

$$
\Delta_F^2
=2d^2-2\max_{\pi,L,M}\sum_i
\left|\operatorname{Tr}\big((W_iM)^\dagger L V_{\pi(i)}\big)\right|.
\tag{2}
$$

For fixed target rotations $L,M$, expand the squared distance between $(A\otimes L)C(V)$ and $C(W)(B\otimes M)$ in control blocks. Each squared norm contributes $d^2$. The cross term before taking the real part is $\sum_{ij}A_{ij}\overline{B_{ij}}\,\operatorname{Tr}((W_iM)^\dagger L V_j)$. The nonnegative matrix $p_{ij}=|A_{ij}B_{ij}|$ has row and column sums at most one by Cauchy–Schwarz. It can be increased entrywise to a doubly stochastic matrix by filling the row and column deficits, which have the same total. For instance add the outer product of the deficit vectors divided by that total when positive. The Birkhoff–von Neumann theorem expresses the completed matrix as a convex combination of permutations. Its pairing with the matrix of nonnegative absolute traces is bounded by the best assignment. This bound is attained by taking $A,B$ on the same permutation with phases chosen separately in each occupied entry. Maximizing the resulting expression over the target rotations proves (2). Thus arbitrary mixing of the control bases cannot improve this optimal fit.

For a gate with diagonal phase blocks, $V_j=\mathrm{diag}(g_{j1},\ldots,g_{jd})$ and $W_i=\mathrm{diag}(h_{i1},\ldots,h_{id})$, both local bases can be restricted to permutations and phases for the Frobenius fit. To see this, expand the absolute values in (2) as the maximization of a real part over one phase per row. With those phases and the row permutation fixed, the remaining expression is linear in $L_{ab}\overline{M_{ab}}$. The same doubly stochastic assignment argument now applies to $a,b$. In particular exact equivalence amounts to independent row and column permutations and row and column phases of the phase matrix. This statement also covers coincident rows, columns and entries.

For a simple value of (2), take all $V_j=I$ and $W_j=Z^j$ for $j=0,\ldots,d-1$, where $Z$ is the diagonal clock matrix with consecutive $d$th roots of unity. For every $d\ge3$ the squared distance is $2d^2-2d\sqrt d$. Indeed (2) reduces to maximizing $\sum_j|\mathrm{Tr}((Z^j)^\dagger N)|$ over a single unitary $N$. Orthogonality of the normalized clock powers and Bessel's inequality bound the sum of squares by $d^2$. Cauchy–Schwarz bounds the sum by $d\sqrt d$. For equality choose $N$ diagonal with entries $u_k=\exp(\pi i k(k+\eta)/d)$, where $\eta=0$ for even $d$ and $\eta=1$ for odd $d$. This is periodic modulo $d$. Each nonzero cyclic shift has zero autocorrelation, because $\overline{u_k}u_{k+t}$ is a constant times $\exp(2\pi i kt/d)$. Thus all the discrete Fourier coefficients have absolute value $\sqrt d$ and equality follows. This example illustrates the distance formula.

## Operator-norm stability

Let $\Delta_\infty$ be the analogous four-rotation minimum in operator norm, and let $D$ be the minimum of $\max_i\|W_i-z_i L V_{\pi(i)}R\|_\infty$ over the parameters in (1). Then

$$
\Delta_\infty\ \le D\ \le 2\sqrt{\lfloor(d+1)^2/4\rfloor}\,\Delta_\infty.
\tag{3}
$$

The first inequality uses monomial control rotations. For the second choose optimal rotations giving error $e=\Delta_\infty$. Each compressed control block has norm error at most $e$. In a unitary $A$ there is a permutation with $|A_{i,\pi(i)}|\ge1/\sqrt{h}$ for all $i$, with $h=\lfloor(d+1)^2/4\rfloor$. To prove this, apply Hall's theorem to the entries at least that large. If $k$ rows meet fewer than $k$ columns, at most $k-1$ marked columns can be enlarged to a set of exactly $k-1$. The squared mass from these rows to its complement is at least one by column normalization. All $k(d-k+1)$ entries in that complement are strictly below the threshold, whereas $k(d-k+1)\le h$. This gives a contradiction. On the matching, $\big||A_{ij}|-|B_{ij}|\big|\le e$ by the block error and the reverse triangle inequality. Align their phases, choosing any phase for a zero $B_{ij}$. The error of the two unitary blocks after this alignment is at most $2e/|A_{ij}|$. Taking the maximum proves (3).

## Coverage and a gate outside the class

For any candidate $U$, consider $W=SU$ and its left matrix span $\mathcal S$, obtained by contracting the right leg of $W$ against arbitrary linear functionals. A convenient form of the known controlled-unitary test is that the family $XY^\dagger$, $X,Y\in\mathcal S$, commutes pairwise. It suffices to test basis pairs. Necessity follows from local two-sided diagonal form on the control. For sufficiency these products form an adjoint-closed family of commuting normal matrices after taking their linear span. Diagonalize them all on the output control. For two different output row indices, the spans of the corresponding row vectors of the transformed $X$ are orthogonal. Each of the $d$ row spans is nonzero since $W$ is onto. Thus they are one-dimensional in the $d$-dimensional input and another control unitary diagonalizes all $X$ on the two sides. The resulting diagonal blocks of $W$ are unitaries. The right-control test is identical with the legs exchanged. [Chen and Yu, Lemma 5](https://arxiv.org/abs/1407.5464)

For Schmidt rank one, two or three of $SU$ the known structure theorems guarantee control on at least one side. Find the available sides of both gates using the preceding test. These side labels are invariant under local rotations. If the sets differ the gates are inequivalent. Otherwise choose a common side and use (1). For higher rank our criterion continues to apply whenever the two gates are controlled from a common side after removing the swap.

For example over $\mathbb Z_3$, the permutation $|i,j\rangle\mapsto |i+j,i+2j\rangle$ and its reshuffling are unitary (the linear map is invertible and each off-diagonal coefficient is invertible). For $SU$ the two off-diagonal coefficients are also nonzero: with fixed left output and left input, each right block is a distinct matrix unit. Its Schmidt rank is nine, greater than the largest possible one-sided control rank of three. Thus this treatment leaves genuine dual-unitary gates outside its scope.

The December 8 preprint by Cárdenes Wuttig, Sous and Sommers gives a broader classification for $d=3$. Our results concern the equivalence decision and stability on a specified family for every $d$, including $d>3$. The general higher-dimensional classification and the registered dimension bound for arbitrary smooth families are open in the present work. [Two-qutrit classification](https://arxiv.org/abs/2612.13676) · [Review of dual-unitary circuits](https://arxiv.org/abs/2505.11489) · [PC-2711](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2711)
