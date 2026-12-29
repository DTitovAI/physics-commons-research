# An explicit neighbourhood of the critical two-qutrit orbit

Denis Titov · Independent researcher · Problem 70 · Partial result

## 1. Statement

In $\mathbb C^3\otimes\mathbb C^3$ let $P_-$ denote the antisymmetric projection and let
$$
P_0=P_-+|33\rangle\langle33|,\quad
t=(1+\sqrt{17})/4,\quad q=(\sqrt{17}-3)/2,\quad R(P)=I+tP.
$$
We use Frobenius distances of the **projectors**, and $\Gamma$ is transpose on the second subsystem. Write $\mathcal O$ for the orbit of $P_0$ under the two independent local unitary groups.

**Theorem 1.** For every rank-four orthogonal projector $P$, if
$$
\operatorname{dist}(P,\mathcal O)\le9/50,
$$
then $R(P)$ is separable. This includes arbitrary complex perturbations of the subspace. Mixing with $I$ gives the conclusion for every smaller nonnegative coefficient of $P$. At $P_0$ any larger coefficient gives a negative partial transpose.

The coefficient is the absolute-PPT endpoint of this spectrum, as in [Arunachalam, Johnston and Russo, Theorem 7](https://arxiv.org/abs/1405.5853). The corresponding white-noise weight in $pI/9+(1-p)P/4$ is $9/(9+4t)$. The theorem concerns a quantitative part of the unitary orbit. We give a direct proof. We use the [two-by-three PPT criterion](https://arxiv.org/abs/quant-ph/9605038) and the [bipartite separable ball](https://arxiv.org/abs/quant-ph/0204159) in the form $8\operatorname{Tr}(H^2)\le(\operatorname{Tr}H)^2$ for a Hermitian nine-by-nine matrix of nonnegative trace. This condition implies positivity by Cauchy–Schwarz on the other eight eigenvalues if any eigenvalue were negative.

## 2. An interior ball on a prescribed face

Use row vectorization $|U\rangle=\sum U_{ij}|ij\rangle$. Let $e=|I_3\rangle/\sqrt3$ and $K=I-ee^*$. We claim that
$$
E=KEK=E^*,\qquad \|E\|_F\le7/20
\quad\Longrightarrow\quad K+E\text{ is separable}.                         \tag{1}
$$

Choose a uniform unit vector $x$ in $\mathbb C^3$, $Q=I_3-xx^*$. In $\mathbb C^3\otimes\operatorname{ran}\bar Q$ take the projectors
$$
D=Q\otimes\bar Q-|Q\rangle\langle Q|/2,\quad
C=xx^*\otimes\bar Q,\quad J=D+C.
$$
They satisfy $DC=0$, $Je=0$. With probability one half exchange the two systems in the entire construction. The seed $2D+C$ has eigenvalues 2 and 1 on the three- and two-dimensional summands of $J$. Its partial transpose has minimum eigenvalue 1 on the transposed six-dimensional slice. In fact it suffices to take $x$ to the third coordinate by $U\otimes\bar U$. On the two-by-two subspace the partial transpose is twice identity minus swap, and it is identity on the remaining two dimensions. The mean of the seed is $K$, by covariance and trace eight. Indeed the conjugation action of the unitaries is irreducible on complex traceless matrices. Diagonal phases isolate off-diagonal units, permutations move these to all pairs and plane rotations give diagonal differences. Any nonzero traceless diagonal also yields an off-diagonal entry after a rotation.

The self-adjoint map $\mathcal S(H)=\mathbb E[JHJ]$ has spectrum with multiplicities
$$
 (0,17),\ (5/8,1),\ (1/2,8),\ (17/40,8),\ (7/20,20),\ (133/360,27).
$$
For a reproducible rational verification, its row $ij,kl$ and column $ab,cd$ are the mean of $J_{ij,ab}J_{cd,kl}$, averaged also with both subsystem indices interchanged. Before the interchange
$$
 J_{ij,kl}=\delta_{ik}(\delta_{jl}-\bar x_j x_l)
 -(\delta_{ij}-x_i\bar x_j)(\delta_{kl}-\bar x_k x_l)/2 .
$$
Discard monomials with unequal counts of $x_i$ and $\bar x_i$ for some $i$. For equal counts $m_i$ the mean is $2\prod_i m_i!/(2+\sum m_i)!$, by the uniform simplex law of the three squared moduli. The [exact replay](slice.py) builds this rational matrix, checks its support and spectrum. The nonzero dimensions sum to 64, the dimension of matrices supported in $K$.

Put $H=\mathcal S^+ E$ using the inverse on this support. Then $\|H\|_F\le1$. The perturbed seed $2D+C+JHJ$ is positive on $J$ and vanishes on its orthogonal complement. Its partial transpose is still positive on the transposed slice since partial transpose preserves Frobenius norm, which dominates the operator norm. Both claims hold at equality. The low-dimensional PPT criterion makes the seed separable, and averaging in the closed separable cone proves (1).

## 3. Filtering the reference state

Let $l=(1,1,q)$, $L=\operatorname{diag}(l)$, $B=\sqrt L\otimes\sqrt L$ and $X=B R(P_0)^\Gamma B$. Directly,
$$
 X=(1+t/2)L\otimes L-(t/2)|L\rangle\langle L|+t q^2|33\rangle\langle33|.
$$
Thus $Xe=0$ by $t(1+q)=2$ and $(1+t)q=t$. In particular the fixed vector $|L\rangle$ has zero expectation on $R(P_0)^\Gamma$ and negative expectation for any increase of $t$.

For $c=21/25$, $X-cK$ is separable. Its off-diagonal entry between $ii$ and $jj$ equals $-w_{ij}$ with $w_{ij}=t l_i l_j/2-c/3>0$. Its diagonal on $ij$ is $(1+t/2)l_i l_j-c\ge w_{ij}$ for $i\ne j$. The diagonal at $ii$ is the sum of incident weights since $e$ is killed. For each pair use $w_{ij}$ times the mean of the unnormalized product projectors onto
$$
(|i\rangle+z|j\rangle)\otimes(|i\rangle-\bar z|j\rangle)
$$
over the fourth roots of unity $z$. The remaining terms are nonnegative diagonal entries. These comparisons are included in the exact replay. In particular (1) works at $X$ with perturbation norm at most $7c/20=0.294$ inside the fixed face.

## 4. Completing one row and column

Rotate $P$ to minimize $\delta=\|P-P_0\|_F$ by local unitaries, possible by compactness. Write $\Delta=P-P_0$ and
$$
 E=B\Delta^\Gamma B,\qquad a=e^*Ee,\qquad b=KEe.
$$
Then $\|E\|_F\le\delta$. We will prove, when $\delta>0$,
$$
 0<a\le\delta^2/3,\qquad
 \|b\|^2/a\le 91/1000+(43/20)\delta^2/2 .                              \tag{2}
$$

This will suffice. Set $g=t(7a/16+\|b\|^2/a)$. The matrix
$$
 H=t(aee^*+eb^*+be^*)+gK
$$
has positive trace and $8\operatorname{Tr}H^2-(\operatorname{Tr}H)^2=7t^2 a^2+16t^2\|b\|^2-16tag=0$. It is separable by the bipartite ball. Now
$$
 B R(P)^\Gamma B = H + (X-cK) + ((c-g)K+tKEK).
$$
For $\delta\le9/50$ equation (2) gives $g<0.168$ and $t\delta<(7/20)(c-g)$ using $t<1.281$. Apply (1) to the last bracket after scaling. At $\delta=0$ the reference construction already suffices. Invertible local filtering and partial transpose both preserve the separable cone in both directions.

## 5. The linear contribution at a nearest orientation

Write $F$ for swap, $W=(L\otimes L)F$, $P_h=I-P_0$. The ranges of $P_0,P_h$ are low and high spectral subspaces of $W$. The low eigenvalues are $-1,-q,-q,q^2$, the high ones $q,q,1,1,1$. Thus
$$
 3a=\operatorname{Tr}(W\Delta),\quad
 (q-q^2)\delta^2/2\le3a\le2\delta^2/2.
$$
The diagonal blocks remove and add a mass $\delta^2/2$ each.

Decompose $\Delta=T+T^*+N$, $T=P_h P P_0$, with $N$ block diagonal. Write $b_T,b_N$ for the contributions of $T+T^*$ and $N$ respectively. The nearest orientation condition implies both partial traces of $T$ are Hermitian. Indeed varying either local unitary gives zero trace pairing of $[P,P_0]=T-T^*$ against every corresponding local skew-Hermitian generator.

Let $A_{ij}=(E_{ij}-E_{ji})/\sqrt2$ for $i<j$ be the skew basis, with $E_{ij}$ a matrix unit. Write
$$
 T=\sum_{i<j}|S_{ij}\rangle\langle A_{ij}| + |S_0\rangle\langle E_{33}|.
$$
All $S$ are symmetric, with zero entry at $(3,3)$. The two partial traces are $\pm\sum S_{ij}A_{ij}^*+S_0 E_{33}$. Hence $S_0 E_{33}=0$ by Hermiticity and the zero corner, and $C_0=\sum S_{ij}A_{ij}^*$ is Hermitian.

Use the two-by-two upper corners of $D_0=\sum S_{ij}E_{33}A_{ij}^*$ and $R_0=S_{12}A_{12}^*$, denoted $D_2,R_2$. The first matrix is supported on that corner, and there $D_2+R_2$ is Hermitian. Put $s=\|(D_2-D_2^*)/2\|_F$. The rule
$$
 (|U\rangle\langle V|)^\Gamma |I_3\rangle=|U\bar V\rangle
$$
applied after filtering (replace $U,V$ by $\sqrt L\,U\sqrt L,\sqrt L\,V\sqrt L$) gives $\sqrt3\, b_T$ as the vectorization of $(1-q)(D_0-D_0^*)$. Here the contribution from $C_0$ cancels by Hermiticity, and the term from $S_0$ vanishes. The trace is zero, equivalently because $W$ is block diagonal. In particular this is skew-Hermitian on the upper corner.

The weighted cost satisfies
$$
 \operatorname{Tr}(W(TT^*-T^*T))\le3a .
$$
Indeed $P_h P P_h=H_1$, $P_0(I-P)P_0=H_0$ give $TT^*=H_1-H_1^2$, $T^*T=H_0-H_0^2$, and $H_1,H_0$ have equal trace and equal Frobenius norms, the latter by taking traces of the identities for $TT^*,T^*T$. The difference of the discarded squares has nonnegative pairing with $W$ by the spectral gap.

For the reverse estimate, sum squared entries of $T$ in the eigenbases with weights equal to the high minus low eigenvalues. Its block from $A_{12}$ to the top symmetric corner costs twice the squared norm of the upper corner of $S_{12}$, hence $4\|R_2\|_F^2\ge4s^2$. The block from $A_{j3}$ to $(E_{i3}+E_{3i})/\sqrt2$ has entries $2(D_2)_{ij}$ and gap $2q$, costing $8q\|D_2\|_F^2\ge8q s^2$. All other costs are nonnegative. Thus
$$
 \|b_T\|^2/a\le(1-q)^2/(1+2q)<91/1000.                                \tag{3}
$$

## 6. The quadratic contribution

By spectral decompositions of $H_1,H_0$, $N=H_1-H_0$ is a nonnegative weighted sum of $|V\rangle\langle V|-|U\rangle\langle U|$ with total weight $\delta^2/2$, where $V$ and $U$ are unit matrices in the high and low spaces respectively (unit Frobenius norm). For instance use the product of the two lists of normalized weights. Write $U=A+zE_{33}$, $A^\top=-A$, $r=|z|^2$. Put a tilde over a matrix for multiplication by $\sqrt L$ on both sides. In the contraction rule above this pair produces
$$
 C+J=\tilde V\overline{\tilde V}-\tilde U\overline{\tilde U},\qquad
 C=\tilde V\tilde V^*+\tilde A\tilde A^*-\beta E_{33},\quad
 \beta=q^2 r .
$$
Here $J=-q(\bar z\tilde A E_{33}+zE_{33}\overline{\tilde A})$ is skew-Hermitian with only off-corner entries. Thus after projection off the trace this contribution is real-orthogonal to $b_T$. Also $\|J\|_F^2=2\beta\|\tilde A e_3\|^2\le\beta(1-r)$ where $e_3$ is the third coordinate vector.

Set $h=\operatorname{Tr} C$. We have $q-q^2\le h\le 2-(1+q^2)r$, since $\|\tilde V\|_F^2\in[q,1]$ and $\|\tilde A\|_F^2\le1-r$. The positive matrix $C+\beta E_{33}$ has trace $h+\beta$. Thus $\|C\|_F^2\le(h+\beta)^2+\beta^2$. We obtain
$$
 \frac{\|C-hI_3/3+J\|_F^2}{h}
 \le\frac{2h}3+2\beta+\frac{\beta(2\beta+1-r)}h<43/20.
$$
Indeed the first two terms sum to at most $4/3$ since $2q^2<1$. The numerator in the last term increases in $r\in[0,1]$ since $q^2>1/4$, and is at most $2q^4<1/5$. The denominator exceeds $0.245$.

Each pair contributes $h/3$ to $a$ and $(C-hI_3/3+J)/\sqrt3$ in vectorized form to $b_N$. Cauchy–Schwarz with the weights in $N$ gives
$$
 \|b_N\|^2\le(43/20)(\delta^2/2)a .
$$
The orthogonality to $b_T$ is for the real part of the inner product, which suffices to add squared norms. Together with (3) this proves (2) and Theorem 1.

## Scope

The two-plane averaging argument is a calculation on a 64-dimensional face. The row completion is needed for arbitrary rotations out of that face. The proof gives no assertion of separability for projectors outside the specified orbit neighbourhood on this basis alone. In particular it does not decide whether absolute PPT implies separability in every dimension.
