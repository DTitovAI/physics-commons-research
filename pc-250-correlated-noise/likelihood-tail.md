# A finite BB84 witness at 13.365% and a linear compression bound

For symmetric error $q=0.13365$ take inner length $m=16{,}384$, lattice spacing $1$, sites $-41,\ldots,41$, forward weights proportional to $\exp[-(s-5/2)^2/32]$, and reflected weights for the other hypothesis. An outer length of $2{,}097{,}152$ suffices. These finite lengths feed the asymptotic one-way code of the [main proof](proof.md#an-affinity-test-with-a-finite-outer-block). The following estimate handles the tail of the direct finite-dimensional matrix calculation.

## A compression lemma

Let $\rho$ have trace one, let $J$ be a self-adjoint unitary, and suppose $J\rho J\preceq R\rho$ with $R\ge1$. Let $P$ be a projection commuting with $J$, let $\epsilon=\operatorname{Tr}[(I-P)\rho]$, and set $B=(P\rho P)^{1/2}$ on the retained space. Denote the two parity projections there by $\Pi_\pm$. Then
$$1-\operatorname{Tr}(\sqrt\rho J\sqrt\rho J)\ \le\
4\|\Pi_+B\Pi_-\|_{\rm HS}^2+(\sqrt R+3)\epsilon.$$

Indeed, write $\sqrt\rho=\left(\begin{smallmatrix}D&K\\K^*&F\end{smallmatrix}\right)$ in the decomposition $P\oplus(I-P)$. Then $B^2=D^2+KK^*$, and square-root monotonicity gives $T=B-D\succeq0$. Write $J_P,J_Q$ for the two restrictions of $J$. The likelihood assumption and square-root monotonicity imply $J_P B J_P\preceq\sqrt R\,B$ and $J_P D J_P\preceq\sqrt R\,D$. The second inequality follows by first taking the square root on the full space and then compressing. Therefore
$$\begin{aligned}
\operatorname{Tr}(B J_P B J_P-D J_P D J_P)
&=\operatorname{Tr}\big[T(J_P B J_P+J_P D J_P)\big]\\
&\le \sqrt R\,\operatorname{Tr}[T(B+D)]
=\sqrt R\,\|K\|_{\rm HS}^2.
\end{aligned}$$
The remaining terms in the full affinity are $2\operatorname{Re}\operatorname{Tr}(KJ_Q K^*J_P)$ and $\operatorname{Tr}(FJ_QFJ_Q)$. The first is at least $-2\|K\|_{\rm HS}^2$ by Cauchy–Schwarz, and the second is nonnegative since it is the trace of a product of positive matrices. As $\|K\|_{\rm HS}^2\le\epsilon$ and $\operatorname{Tr}B^2=1-\epsilon$, the parity identity from the [finite certificate](finite-certificate.md#eves-calculation) gives the asserted bound.

## Application and replay

For the lattice prior with shift $\mu>0$, variance parameter $v$, step $h$ and radius $r$, reflection changes every positive weight by a factor no greater than $R=\exp(2\mu rh/v)$. The inequality between the two state mixtures follows term by term in the positive semidefinite order. In this witness $\sqrt R=\exp(205/32)<606$.

The original 224-bit Schur run covered sectors 1603 through 2775 and retained 125 Dicke coordinates per sector. It enclosed the omitted probability below $7.556\cdot10^{-10}$. Its initial generic square-root tail estimate gave an inconclusive lower bound. Applying the lemma to the *same* retained sum gives $C_E-C_B>9.61\cdot10^{-6}$. The independent finite outer comparison gives a logarithmic entropy ratio above $1.09$. These bounds apply to the specified lattice at finite inner and outer lengths.

The [original run output](finite-16384-original.json) retains the upward endpoint of $D_{\rm old}=4(\sqrt{S}+\sqrt{3e})^2$, where $S$ is the program's accumulated upper estimate for the squared parity norm and $e$ is the program's upper endpoint for the leakage. The short verifier reconstructs an upper estimate for $\sqrt S$ as $\sqrt{D_{\rm old}^{\rm upper}}/2-\sqrt{3e^{\rm lower}}$. In this formula $e^{\rm lower}$ is the lower endpoint of the printed ball enclosing the stored *upper bound* $e$, so the subtraction is conservative. The new formula also uses $e^{\rm upper}$ in its additive term. No digits omitted in formatting are needed. The same verifier compares the lemma with full square roots of small matrices. A second program recomputes the 1,173 compressed sectors from the original input, independently rebuilding candidate square roots in double precision and validating all residuals with Arb.

~~~sh
python verify_tail_bounds.py
python verify_likelihood_tail.py 16384 .13365 2.5 16 1 41 125 --workers 5
~~~

The compressed sectors and the projected weight are rebuilt from the explicit density matrices in the [finite construction](finite-certificate.md). The Hellinger overlap here is the order-one-half Petz affinity. The one-way key statement follows from the [binary testing and entropy argument](proof.md#an-affinity-test-with-a-finite-outer-block).

## Independent rebuild of the finite witness

The second calculation reconstructs every retained Schur block from the parameters above. It uses a binary64 eigensolver solely to suggest a positive Gram approximation $G$. For its residual $D=G^2-A$, decomposing into individual rows gives $\|D\|_1\le\sum_i(\sum_j |D_{ij}|^2)^{1/2}$. The Powers–Størmer inequality gives $\|G-\sqrt A\|_{\rm HS}^2\le\|D\|_1$. The even-to-odd block accounts for at most one half of this squared norm because its adjoint is the odd-to-even block. Arb encloses all residuals and row norms. This calculation independently certifies the same outer length of 2,097,152. A predecessor using a coarser operator-norm bound also certified positivity, with 4,194,304 outer blocks. [Full numeric outputs](finite-16384-independent.json) · [Powers and Størmer](https://doi.org/10.1007/BF01645492)
