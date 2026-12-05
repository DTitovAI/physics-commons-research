# Finite protocol certificates

The input specifies a square inner length $m$, error rate $q$, positive mean $\mu$, variance parameter $v$, grid step $h$ and radius $J$ with $Jh<\sqrt m$. The forward prior on $s=jh$, $-J\le j\le J$, has mass proportional to $\exp[-(jh-\mu)^2/(2v)]$. The reverse prior reflects the grid. This defines a concrete finite classical preprocessing map. Probabilities can also be replaced with nearby dyadics since positivity is strict. The variance parameter in this lattice formula need not equal the exact variance of the finite distribution.

## Bob's calculation

Let $t=s/\sqrt m$, $a=1-2q$ and $p_s=(1+at)/2$. One particular word with $j$ negative signs has probability $b_j=\mathbb E[p_s^{m-j}(1-p_s)^j]$. The opposite class has probability $b_{m-j}$. The script sums
$$1-C_B=\sum_{0\le j<m/2}\binom mj\frac{(b_j-b_{m-j})^2}{(\sqrt{b_j}+\sqrt{b_{m-j}})^2}.$$

## Eve's calculation

Schur–Weyl decomposition of $m$ qubits splits a tensor power $R^{\otimes m}$ into blocks $(\det R)^l\operatorname{Sym}^{m-2l}R$, with multiplicity $g_l=\binom ml-\binom m{l-1}$ for $0\le l\le\lfloor m/2\rfloor$. This follows from the two-row irreducible representations of the tensor power of the defining representation of $\mathrm{GL}_2$. Every mixture of the same tensor powers has this common decomposition. The $l$th block uses the normalized symmetric tensor basis (Dicke basis) with degree $d=m-2l$. Conjugation by $Z^{\otimes m}$ multiplies basis index $i$ by $(-1)^{l+i}$. Its factor $(-1)^l$ drops out of conjugation. [Kern and Renes, Appendix](https://arxiv.org/abs/0712.1494)

For each block, absorb the multiplicity into its probability scale. Set $M_k=\mathbb E[(1-t^2)^l t^k]$. Its nonnegative scale is $w_l=g_l q^l(1-q)^{m-l}M_0$. The entries of the remaining matrix are
$$A_{ij}=\left(\frac q{1-q}\right)^{(i+j)/2}\sqrt{\frac{\binom d i}{\binom d j}}
\sum_{r=\max(0,i+j-d)}^{\min(i,j)}
\binom ir\binom{d-i}{j-r}\frac{M_{i+j-2r}}{M_0}.$$
To obtain the sum, fix a binary word of weight $i$ and group words of weight $j$ by their overlap $r$. The single-bit off-diagonal is $t\sqrt{q(1-q)}$ and there are $i+j-2r$ choices of that entry per word pair. This gives exactly the displayed power of $t$. The scalar factor follows from $\det\rho_t=q(1-q)(1-t^2)$.

For any state $A$ and self-adjoint parity $J$,
$$1-\operatorname{Tr}\sqrt A\sqrt{JAJ}=4\|\Pi_{\rm even}\sqrt A\,\Pi_{\rm odd}\|_2^2.$$
All norms with subscript 2 here are Hilbert–Schmidt norms. The script retains a finite interval of sectors and a prescribed number of low-excitation entries in each. These choices give a projection $P$ commuting with parity. The mass omitted is evaluated as $\epsilon=1-\operatorname{Tr}P E_+P$ with an upward interval endpoint. No approximate probability-tail formula enters.

Write $S=\sqrt{E_+}$ in $P$ and $1-P$ blocks as $\left(\begin{smallmatrix}D&K\\ K^*&F\end{smallmatrix}\right)$ and $B=\sqrt{P E_+P}$. Since $B^2=D^2+KK^*$, operator monotonicity gives $B\succeq D$. Hence $\|B-D\|_2^2\le\operatorname{Tr}(B^2-D^2)=\|K\|_2^2$. The identity $\epsilon=\|K\|_2^2+\|F\|_2^2$ then yields
$$\|S-(B\oplus 0)\|_2^2\le 3\epsilon.$$
The compression contributes at most $\sqrt{3\epsilon}$ to the even-to-odd norm.

For each retained positive matrix the eigensolver returns candidate eigenvectors and positive candidate eigenvalues. The verified approximant $G$ is a sum of positive outer products of their real vectors, with nonnegative weights. Using Arb balls, the verifier upper-bounds the maximal absolute row sum of $G^2-A$ by $\delta$. The exact approximant is symmetric, so this bounds its operator norm. From $G^2\preceq A+\delta I$ and $A\preceq G^2+\delta I$, square-root monotonicity gives $-\sqrt\delta I\preceq G-\sqrt{A}\preceq\sqrt\delta I$. In block dimension $k$ the Hilbert–Schmidt error is at most $\sqrt{k\delta}$. Squared individual norm bounds are summed with the positive block weights, followed by the global compression correction. Both the fast and high-precision eigensolver produce independently checkable residual bounds; their approximate eigenvectors have no standalone authority.

The result is a lower bound on $C_E-C_B$. When positive, the code doubles an even outer length until the finite entropy comparison in the proof becomes strictly positive using interval endpoints. The resulting length refers to one logical bit before the asymptotic, one-way Devetak–Winter code. Explicit finite inner and outer lengths provide independent subthreshold examples. The limiting theorem establishes all strict errors below its endpoint. [Finite outer-block proof](proof.md#an-affinity-test-with-a-finite-outer-block)
