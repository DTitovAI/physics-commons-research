# Two product rays, arbitrary logical density matrices

This strengthens the negative direction of [Theorem 1](proof.md) for binary codes. Use its channel conventions. All norms without a subscript in operator comparisons are spectral norms.

**Theorem 3.** Fix two distinct product rays $U,V$ of the same finite block length. Throughout the respective closed high-noise intervals starting at $q_*$, for all sufficiently large $n$, **every mixed state supported on**
$$
 \operatorname{span}\{U^{\otimes n},V^{\otimes n}\}
$$
has strictly negative coherent information. This conclusion is uniform over the logical density matrix, including off-diagonal entries and arbitrarily small eigenvalues. Pure states always give zero. Together with the positive construction this gives the exact threshold for the eventual success of these binary repetition spaces.

Here is an explicit sufficient condition also covering varying pairs of $N$-qubit product rays. For their site distances $v_j$ set $D=\sum v_j$, $R=\sum v_j^2$ and use $\zeta$ from the [common-parameter comparison](petz.md). Put
$$
 \Gamma=\tfrac1{25}\max(\zeta D,R/5000),\qquad
 \Lambda=\log(1+2\cdot10^N).
$$
It suffices that $D\ge 2\log 2$ and
$$
 \Gamma>\sqrt{2000D}+\log\big(16(80+1600\Lambda)(5+\Lambda)\big). \tag{S1}
$$
For the stated fixed pair, $N$ is linear in $n$, $R$ grows linearly with positive slope, and the right side is sublinear.

## 1. Coherence factors out of an entropy bound

Write $U,V$ now for the two full product signals of length $N$. A purification of any mixed input in their span has the form
$$
 (\sqrt p\, |r_1\rangle U+\sqrt{1-p}\,|r_2\rangle V)/\sqrt Z,
 \quad 0<p<1,\quad\langle r_1|r_2\rangle=h\in[0,1),
$$
where reference vectors have unit norm and phases can be absorbed into the signals. The normalization $Z$ satisfies $1/2\le Z\le 3/2$ since $|\langle U|V\rangle|\le e^{-D/2}$. Let $\mathcal B$ be the channel on the full block, and set
$$
 C=p\mathcal B(UU^\dagger),\quad F=(1-p)\mathcal B(VV^\dagger),\quad
 X=\sqrt{p(1-p)}\,\mathcal B(UV^\dagger).
$$
The two by two block with diagonal $C,F$ and upper right $X$ is positive. Write $S=C+F$, $M=S+h(X+X^\dagger)$. The receiver marginal is $M/Z$.

The lower bounds $S\ge10^{-N}I$ and $M\ge t_0 I$, $t_0=10^{-N}/2$, hold also for two-Pauli. In the original axes each one-site channel contains, in completely positive order, $0.4$ times the equal mixture of complete $X$ and $Z$ dephasings. The latter mixture has probabilities $(1/2,1/4,0,1/4)$ and maps each single-qubit state above $I/4$ in operator order. Its tensor product maps every density matrix above $4^{-N}I$, by the measure-and-prepare representation. Condition on the first outcome, apply induction to the remaining inputs, then sum the prepared first states. Expanding the full tensor channel into positive summands proves the asserted floor.

For positive definite $H$, write
$$
 \mathcal L_H(A)=\int_0^\infty (H+tI)^{-1} A(H+tI)^{-1}\,dt .
$$
This is the derivative of $\log$ at $H$, a positive self-adjoint map taking $H$ to $I$. Operator concavity gives $\log\rho\le\log H+\mathcal L_H(\rho-H)$, with a limiting interpretation in traces for singular $\rho$. Apply this to the joint reference and receiver state $\rho$, with $H=I_{\rm ref}\otimes M/Z$. It gives
$$
 H({\rm ref}|B)\ge1-\operatorname{Tr}\rho\mathcal L_H(\rho)
 =\frac{2(1-h^2)}{Z}\left[\operatorname{Tr} C\mathcal L_M(F)
 -\operatorname{Tr}X^\dagger\mathcal L_M(X)\right]. \tag{S2}
$$
For the equality choose $r_1=(1,0)$, $r_2=(h,\sqrt{1-h^2})$. In $Z\rho$ the diagonal blocks are $Y=C+h(X+X^\dagger)+h^2 F$ and $(1-h^2)F$, and the upper right block is $\sqrt{1-h^2}(X+h F)$. Expand using $\operatorname{Tr} M\mathcal L_M(M)=Z$. The two cross terms cancel. Since $I_c=-H({\rm ref}|B)$, it remains to show that the bracket is strictly positive, without dividing any error estimate by $1-h^2$.

## 2. Integrated comparison, including small eigenvalues

Put $I_0=\operatorname{Tr} C\mathcal L_S(F)$ and $J_0=\operatorname{Tr}X^\dagger\mathcal L_S(X)$. We prove that the bracket in (S2) is at least
$$
 I_0/2-(80+1600\Lambda)J_0. \tag{S3}
$$

At each $t>0$ perform congruence by $(S+tI)^{-1/2}$, denoting the transformed $C,F,X,Y$ by $c,f,x,y$. Then $c+f\le I$ and $L=I+h(x+x^\dagger)$ is the transform of $M+tI$. Its eigenvalues $\ell_i$ lie in $(0,2]$ because $0\le M\le 2S$. Write $R_t=L^{-1}$. The integrand in the bracket equals
$$
 \operatorname{Tr} cR_t fR_t-\operatorname{Tr} x^\dagger R_t x R_t.
$$
Split its double sum in an eigenbasis of $L$ according as both indices are good ($\ell_i\ge1/4$) or at least one is bad. Let $Q$ be the good projection and $R_g=Q R_t$. Write $\|\cdot\|_F$ for the Frobenius norm.

On the good square the positive contribution is $\|\sqrt c R_g\sqrt f\|_F^2\ge \operatorname{Tr}(cf)/2-\|I-R_g\|_F^2$. This follows from $\|A+B\|^2\le2(\|A\|^2+\|B\|^2)$ and the contraction bounds. We have $\|I-R_g\|_F^2\le16\|I-L\|_F^2\le64\|x\|_F^2$, while the subtracted term on that square is at most $16\|x\|_F^2$.

On the complementary mask one may replace $(c,x)$ by $(y,z)$ where $z=x+hf$. The difference of the two sums is unchanged because the mask and weights $(\ell_i\ell_j)^{-1}$ are symmetric, just as in (S2). Now $0\le y\le L$ and
$$
 \begin{pmatrix}L&z\\ z^\dagger&f\end{pmatrix}\ge0.
$$
This follows by adding $h$ times the second block row to the first and likewise for the columns, then increasing the upper diagonal block. Thus $z^\dagger R_t z\le f$, and $\|z\|^2\le2$. In the first sum the bad-bad square is nonnegative, as a trace product of positive matrices with diagonal weights. Each mixed rectangle has absolute value at most $8\sum_{\rm bad}1/\ell_i$, since the good inverse weight is at most four and the row norms of $y,f$ are at most two and one. In the subtracted sum the bad columns contribute at most $\sum_{\rm bad}1/\ell_i$ by the Schur complement. The bad rows restricted to good columns contribute at most $8\sum_{\rm bad}1/\ell_i$. The total loss on this mask is therefore at most $25\sum_{\rm bad}1/\ell_i$.

To integrate, order the eigenvalues increasingly and put $t_i=\sup\{t\ge0:\ell_i(t)\le1/2\}$, zero for an empty set. By the min-max principle $\ell_i(t)\le1/2$ means that on some $i$-dimensional subspace $2M+tI\le S$ as quadratic forms. This holds for an initial interval with $t_i\le1$. For a bad $\ell=\ell_i(t)$ there is such a dimension-$i$ subspace with $M+tI\le\ell(S+tI)$. On it $M\le\ell S$ and $S\ge 3(t_0+t)I/(4\ell)$. Hence $2M+(t_0+t)I/(4\ell)\le S$, giving $1/\ell\le4t_i/(t_0+t)$. Also
$$
 \sum_i t_i \le 4\int_0^\infty\|L-I\|_F^2\,dt\le16 J_0.
$$
Integrating the bad reciprocal weights therefore costs at most $64\Lambda J_0$. Combining both masks yields (S3).

## 3. Uniformity in the prior

Let $\sigma_{F,i}$ denote the unweighted conditional outputs of the two rays for $F=B,E$ with the index $F$ used here just as a label. Define the weighted overlaps
$$
 W_F(s)=p^s(1-p)^{1-s}\operatorname{Tr}\sigma_{F,1}^s \sigma_{F,2}^{1-s}.
$$
Choose $s$ minimizing $W_B$ on the closed unit interval. By (P1), multiplicativity and the upper bound one on the unweighted single-site receiver overlap,
$$
 W_E(s)\le e^{-\Gamma} W_B(s).
$$

First, $I_0\ge W_B(s)e^{-\sqrt{2000D}}/8$. Indeed the test $\mathcal L_S(C)$ lies between zero and identity and its weighted binary error is $2 I_0$. The eigenvector argument of (3) in the main proof bounds the error below by half the classical minimum sum for the weighted eigenvalues. This argument works for a positive contraction by $P^2\le P$ and $(I-P)^2\le I-P$. Use the same tilt as in section 4 there, adding the constant $\log(p/(1-p))$ to the log likelihood. The variance is at most $1000D$. At an interior minimum the tilted log likelihood has mean zero. At $s=0$ the mean is nonnegative and one needs only a lower bound on the log likelihood. At $s=1$ the mean is nonpositive and one needs only an upper bound. In all cases at least half of the tilted mass contributes at least the factor $e^{-\sqrt{2000D}}$ relative to its weighted geometric mean. This proves the estimate.

Second, $J_0\le(5+\Lambda)W_E(s)$. In the receiver eigenbases the two pure joint outputs have Schmidt expansions. Squaring the $(i,j)$ entry of $X$ in modulus gives the product of the corresponding eigenvalues of $C,F$ times the squared overlap of the paired environment vectors. Therefore
$$
 W_E(s)=\operatorname{Tr} X^\dagger C^{s-1} X F^{-s}.
$$
The integrand of $J_0$ is bounded above by $W_E(s)/t$ since
$$
 (S+tI)^{-1}\le(C+tI)^{-1}\le t^{-s}C^{s-1},\qquad
 (S+tI)^{-1}\le(F+tI)^{-1}\le t^{s-1}F^{-s}.
$$
The two factors in the squared norm bound can be increased independently. For $0<t<t_0$, compare both with twice the resolvent at $t_0$ using the floor on $S$. For $t>1$ use $\|X\|_F^2/t^2\le W_E(s)/t^2$. Integration gives the claim, including for arbitrarily small priors.

Substituting into (S3) proves strict positivity of the bracket under (S1). The prefactor of (S2) is positive for every mixed state. This completes the proof.
