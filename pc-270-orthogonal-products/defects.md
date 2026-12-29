# Keeping the partial traces in the two-copy bound

Companion check to [proof.md](proof.md). This argument refines the two-copy calculation in [Yu §2, equations (1), (4) and (6), with the centered step of §3](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md). Yu credits Peng for the two-copy method. The bounds with the two explicit marginal squares below follow by retaining intermediate terms. The quantitative application in the main proof uses only the unconditional inequality.

Let $W$ be block positive with trace one in dimensions $m,n\ge2$. Define
$$
 \delta=1-\operatorname{Tr}W^2,\quad
 D_A=\operatorname{Tr}_B(W-W^2),\qquad D_B=\operatorname{Tr}_A(W-W^2).
$$
Write $M=\binom{mn}2$. If $\delta=0$, or if $\delta>0$ and
$$
 p=\frac{\|D_A\|_F^2+\|D_B\|_F^2}{2\delta^2}
 \le \frac12+\frac4{M-6}\qquad (M>6), \tag{1}
$$
then $s=w_1+w_2+w_3\le3/2$ for the descending eigenvalues of $W$. For $M=6$ the conclusion always holds. Thus **after reducing to $5\otimes5$**, a strict detector for the endpoint must satisfy $p>151/294$. This condition is on witnesses. It does not decide the separability of an orbit by testing any single one. In particular the criterion is not needed for the unconditional bound in the main note.

## Derivation

Write $A=\operatorname{Tr}_B W$ and $C=W_{xy}=(\langle x|\otimes I)W(|y\rangle\otimes I)$ for arbitrary first-factor vectors. We have
$$
 \|C\|_1^2\le(x^*Ax)(y^*Ay).
$$
Indeed, for any orthonormal basis $f_i$ on the second side, block positivity makes the two-by-two scalar form on $x,y$ positive for each fixed $f_i$. Thus $|f_i^* C f_i|\le\sqrt{(f_i^* W_{xx} f_i)(f_i^* W_{yy} f_i)}$. Summing gives a Cauchy–Schwarz bound independent of the basis. Choose an eigenbasis of a unitary attaining the trace norm in the trace pairing with $C$ and use the triangle inequality. This proves the estimate, including nonorthogonal $x,y$. More generally, summing the squared bounds over both variables in orthonormal bases gives $\|W\|_F\le\operatorname{Tr}W$ even before normalization. A nonzero block-positive matrix therefore has strictly positive trace.

For normalized $W$ sum $\|W_{xy}\|_F^2\le\|W_{xy}\|_1^2$ over an orthonormal basis of $y$ to obtain $D_A\succeq0$. The other marginal satisfies the same property, both have trace $\delta$ and $p\le1$ whenever defined.

Let $U$ be $W\otimes W$ on the antisymmetric subspace of two full copies. Its eigenvalues are the $M$ pair products $z_i=w_jw_k$, $j<k$, hereafter sorted in descending order. Swapping the A factors defines an involution $R$ there. Its two eigenspaces are $\operatorname{Sym}^2 A_{\rm space}\otimes\wedge^2 B_{\rm space}$ and $\wedge^2 A_{\rm space}\otimes\operatorname{Sym}^2 B_{\rm space}$. Denote the diagonal compressions of $U$ by $K_+, K_-$. Thus $\Omega=U+RUR=2(K_+\oplus K_-)$.

For $C=W_{xy}$ define $d=(x^*Ax)(y^*Ay)-\|C\|_F^2$. If $\sigma_i$ are the singular values of $C$, then $d\ge 2\sum_{i<j}\sigma_i\sigma_j\ge2\|\wedge^2 C\|_F$. Introduce the Hermitian array
$$
  \mathcal D_{ij,kl}= A_{ik} A_{lj}-\operatorname{Tr}(W_{ij}W_{kl}^*).
$$
Its quadratic form on $x\otimes\bar y$ equals $d$. It is therefore block positive, with trace $\delta$, and $\|\mathcal D\|_F\le\delta$ by the same block estimate. In fact **its two marginals are $D_A$ and $\bar D_A$**. For example summing over $j=l$ gives $A_{ik}-\sum_j\operatorname{Tr}(W_{ij}W_{jk})$.

Take independent standard complex Gaussian vectors $x,y$ with unit coordinate variances. The moment $\mathbb E(|x\rangle\langle x|)^{\otimes2}=I+\mathrm{Swap}$ follows by the two index matchings. Using it once on each of the two independent inputs gives
$$
 \mathbb E d^2=\delta^2+2\|D_A\|_F^2+\|\mathcal D\|_F^2
 \le 2\delta^2+2\|D_A\|_F^2 .
$$
Indeed the single swaps give the two marginal purities and both swaps give the full Frobenius square. Contracting $K_+$ on the symmetric factor with $x^{\otimes2}$ on the left and $y^{\otimes2}$ on the right gives $\wedge^2 C$. On the symmetric subspace each moment operator is twice the identity. Consequently $\mathbb E\|\wedge^2 C\|_F^2=4\|K_+\|_F^2$ and $16\|K_+\|_F^2\le \mathbb E d^2$. Interchange the factors for $K_-$. For $t_i=z_i+z_{M+1-i}$ we obtain
$$
 \sum_i t_i^2 \le \|\Omega\|_F^2\le
 \delta^2+\tfrac12(\|D_A\|_F^2+\|D_B\|_F^2). \tag{2}
$$
The first inequality holds because $\operatorname{Tr}(URUR)$ is minimized over relative eigenbases by reverse ordering, using doubly stochastic squared overlaps. With only $p\le1$, (2) gives Yu's estimate $2\delta^2$ as used in the main note.

## Conditional endpoint

We have $\sum_i t_i=\delta$. For $M=6$, symmetry gives $\sum_{i=1}^3t_i=\delta/2$. If $\delta=0$ all $t_i$ vanish. Otherwise centering as in the [main calculation](proof.md) gives for $M>6$
$$
 \sum_{i=1}^3t_i\le\delta\left(3/M+\sqrt{(3/2-9/M)(1+p-1/M)}\right).
$$
Condition (1) makes this at most $3\delta/2$, as seen by squaring.

Assume $s\ge3/2$, so all three leading values are positive. Put $r=\sum_{i=1}^3 w_i^2$, $\alpha=\|W_+\|_F$, $\gamma=\|W_-\|_F$. The top three products sum to at least $(s^2-r)/2$. The negative products among the three lowest have absolute sum at most $\sqrt3\alpha\gamma$ since the squared sum over all opposite-sign pairs is $\alpha^2\gamma^2$. Hence
$$
 (s^2-r)/2\le 3\delta/2+\sqrt3\alpha\gamma
 =3/2-\alpha^2-\tfrac32(\gamma-\alpha/\sqrt3)^2 .
$$
Use $s^2/3\le r\le\alpha^2$ to conclude $s\le3/2$. Equality forces the three leading values all equal to $1/2$, $\alpha^2=3/4$, $\gamma^2=1/4$. Since the negative magnitudes sum to $1/2$ there is only one nonzero negative eigenvalue, $-1/2$. Partial transposition of a two-level Bell pair realizes this spectrum, with $\delta=0$.

The condition cannot be presumed for all block-positive matrices. A product of a pure local state and a maximally mixed qubit has $p=3/4$ even on embedding into large dimensions. It is positive, hence harmless despite failing (1) in $5\otimes5$. To decide the whole endpoint, one needs an argument specifically for witnesses capable of strict detection. [Direct small-matrix consistency checks](matrix_check.py) test (2) and both contractions. They give no general proof by sampling.
