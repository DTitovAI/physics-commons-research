# A joint constraint on the three roofs in four-qubit strong monogamy

## Result

Use the definitions of [PC-91562](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91562). For a pure four-qubit state, write
$$
 T=4\det\rho_A,\quad C_i=C(\rho_{Ai}),\quad R_i=R(\rho_{Ajk}),\quad
 L=T-\sum_i C_i^2 ,
$$
where $i$ ranges over the partners $B,C,D$, and $j,k$ are the other two. The subscript on $R$ indicates the **discarded** qubit. In particular each roof minimizes the average **square root** of the pure three-tangle. Put
$$
 \beta=\frac{\log 3}{\log(3/2)}=2.70951129\ldots,\qquad p_*=2+\beta.
$$

**Theorem.** For every such state with $T>0$,
$$
 \sum_i (R_i/\sqrt T)^\beta\le 1,\qquad
 R_i^2+R_j^2\le T\quad(i\ne j),                              \tag{1}
$$
and, for every $p\ge p_*$,
$$
 \sum_i C_i^2+T^{1-p/2}\sum_i R_i^p\le T.                    \tag{2}
$$
These bounds extend to mixed four-qubit states when $T$ denotes the convex roof of the pure focus tangle. At $T=0$ the three concurrences and the three roofs vanish.

For pure states the **requested cube** satisfies even
$$
 \sum_i R_i^3\le \sqrt{T}\,L
 \quad\text{if}\quad
 L/T\in [0,1/9]\ \cup\ [19/20,1].                            \tag{3}
$$
The high-residual range includes all states with $\sum C_i^2\le T/20$, without symmetry, parity or kernel conditions. The low-residual range is an elementary consequence of the maximum bound. Section 4 gives a further interpolation test for the unscaled question. The unrestricted middle range remains open.

The exponent $p_*$ is sufficient. We claim sharpness only for the scalar relaxation in §2. In particular the universal statement (2) uses power $p_*/2=2.35475564\ldots$ on the squared roof, above the requested $3/2$.

### Context

[Regula et al.](https://arxiv.org/abs/1405.3989) formulate the power proposal. [Regula, Osterloh and Adesso](https://arxiv.org/abs/1604.03419) give counterexamples to a stronger squared-roof version. [Dong et al.](https://arxiv.org/abs/2602.10668) develop weighted and maximum-residual bounds. We recall the maximum bound separately in §3. [Qian, #15886](https://github.com/QingyunQian/OpenProblemHunter/blob/98bbd3901d6c1e664adadc21c9d47e5dfb7bcaac/problems/quantum-information/PC-091562-product-kernel-strong-monogamy/submission/solution.md) gives the squared inequality for a product kernel and a quantitative test. [#16306](https://github.com/gitchw/physics-commons-contributions/blob/2af17cffd51a729b284afa3bdcc4952fe476cd8a/pc91562/proof.md) handles parity states with focus filters by paired zeros and regrouping.

Here one root on **each** discarded qubit puts three upper bounds in a common product basis. Even for unrelated quartics they share the same outcome probabilities. This gives a convex constraint coupling all the roofs, which can be used alongside the maximum bound.

## 1. Three zero outcomes in one basis

Write $r$ for the pure cost extended to subnormalized vectors by homogeneity of degree two. For a triple, arrange the amplitudes as two-component columns on $A$ indexed by $jk=00,01,10,11$, denoted $u,v,w,z$. By the pure [Coffman–Kundu–Wootters identity](https://arxiv.org/abs/quant-ph/9907047) the cost is
$$
 r=2\sqrt{|\det Q|},\qquad Q=uz^{\mathsf T}+zu^{\mathsf T}-vw^{\mathsf T}-wv^{\mathsf T}.
$$
Indeed $Q$ is the spin-flip bilinear matrix up to sign, and its negative determinant is the Cayley quartic. By the arithmetic-geometric mean of the two singular values, followed by the trace norm triangle inequality,
$$
 r\le\|Q\|_*\le 2(\|u\|\|z\|+\|v\|\|w\|).                 \tag{4}
$$

Contract the pure four-qubit vector against a variable bra on $i$. The conditional determinant is a homogeneous binary quartic over the complex numbers. It has a projective zero, also allowing an identically zero polynomial or a zero output. Take that bra normalized as outcome 1 and its orthogonal complement as outcome 0. Do this independently at each of the three partner qubits. Changing bases on the *retained* qubits preserves the zero since the pure cost is local-unitary invariant. Thus all three choices work together. Each roof is bounded above by the cost of its outcome 0, using the two-outcome ensemble for that one discarded qubit.

Let $p_S$ be the probability that exactly the partners in $S$ show 1 in this common basis. Equation (4) gives
$$
 R_i\le X_i+Y_i,\quad
 X_i=2\sqrt{p_\varnothing p_{\{j,k\}}},\qquad
 Y_i=2\sqrt{p_{\{j\}}p_{\{k\}}}.                            \tag{5}
$$
This step does not require that the three minimizing ensembles coincide. Define
$$
 t=\sum_i p_{\{i\}},\qquad
 d=p_\varnothing+\sum_{|S|=2}p_S\le 1-t.
$$
Then $\|X\|_2\le d$. For $t>0$, writing $a_i=p_{\{i\}}/t$, we have $Y=t v(a)$ with
$$
 v_i(a)=2\sqrt{a_j a_k},\qquad a_i\ge0,\quad\sum_i a_i=1 .
$$
When $t=0$ the second vector vanishes. The two-coordinate Euclidean norm of $v$ is at most one, since $v_i^2+v_j^2=4a_k(1-a_k)$.

## 2. The scalar exponent

We prove $\|v(a)\|_\beta\le1$. Write $h=\beta/2$, so $1<h<3/2$. We maximize
$$
 F=(a_1a_2)^h+(a_2a_3)^h+(a_3a_1)^h .
$$
On the boundary $2^{2h}F\le1$. At an interior maximum, with $S=\sum_i a_i^h$, the three positive coordinates have equal values under
$f(x)=x^{h-1}(S-x^h)$.
The derivative changes sign only once from positive to negative. If two distinct coordinates occur, the smaller value cannot be repeated. Indeed along the perturbation that increases one repeated coordinate and decreases the other, the second derivative at zero is $2h f'(x)>0$ at the smaller value (the first variation of $S$ is zero).

It suffices therefore to consider $(1,1,z)/(2+z)$ up to permutation, $0\le z\le1$. The derivative of
$(1+2z^h)/(2+z)^{2h}$
has the sign of $(2-z)z^{h-1}-1$. The product increases from zero until $2(h-1)/h<1$, then decreases to one. There is no interior maximum. At $z=0,1$ the values of $2^{2h}F$ are respectively $1$ and $3(2/3)^\beta=1$. The latter equality proves optimality of $\beta$ for this scalar estimate.

Minkowski's inequality in (5) now gives $\|R\|_\beta\le d+t\le1$, using $\beta>2$, and similarly $\|(R_i,R_j)\|_2\le1$.

## 3. Restoring the focus tangle

An invertible focus filter $H$ followed by normalization with squared norm $N$ scales each $R_i$ and $C_i$ by $|\det H|/N$. For the pure costs this follows from the determinant formula and its two-qubit analogue. For the roofs it follows by mapping subnormalized ensembles bijectively, using [Wootters](https://arxiv.org/abs/quant-ph/9709029) for concurrence. Take $H=(2\rho_A)^{-1/2}$. Then $N=1$ and the factor is $1/\sqrt T$. Applying §2 to the filtered pure state proves (1). Rank one at the focus gives a product with the focus and zero costs.

For clarity, the maximum bound $R_i^2\le L$ follows from the qubit-qubit-block inequality of [Osborne and Verstraete, Eq. (5)](https://arxiv.org/pdf/quant-ph/0502176) with the split $A,i,(jk)$. It gives $T\ge C_i^2+\tau_{A|(jk)}$, with the last term the roof of the pure focus tangle on the triple. In each pure triple ensemble this pure tangle equals the sum of the two squared pair concurrences and $r^2$. Averaging, convexity of concurrence and Jensen give a lower bound $C_j^2+C_k^2+R_i^2$ on any such average. Minimize to conclude.

Set $u_i=R_i/\sqrt T,\ M=\max_i u_i,\ \ell=L/T$. Thus $M^2\le\ell\le1$, and
$$
 \sum_i u_i^p\le M^{p-\beta}\sum_i u_i^\beta\le M^2\le\ell
 \qquad(p\ge 2+\beta).
$$
This gives (2). For mixed states take a focus-tangle minimizing pure ensemble (or use a minimizing sequence). Convexity of the roofs, triangle inequalities and concavity of the square root give (1). For (2), write $t_\nu$ for the pure focus tangles and average with the ensemble probabilities. Hölder gives
$$
 (\mathbb E R_{i,\nu})^p \le
 \mathbb E\!\left[t_\nu^{1-p/2} R_{i,\nu}^p\right]
 \left(\mathbb E t_\nu^{(p/2-1)/(p-1)}\right)^{p-1}
 \le \mathbb E\!\left[t_\nu^{1-p/2} R_{i,\nu}^p\right] T^{p/2-1}
$$
for a minimizing ensemble, with zero contributions at $t_\nu=0$. Convexity of squared concurrence completes the extension. The maximum bound also passes by convexity.

## 4. Where the original exponent follows

We have
$$
 \sum_i u_i^3 \le \min\left(3M^3,\ M^{3-\beta},\
 P(M)\right),\qquad P(m)=m^3+2(1-m^2)^{3/2}.                   \tag{6}
$$
The last bound pairs each other roof with a largest one in (1). The first proves (3) when $\ell\le1/9$. Also (6) yields a test depending only on $T,L$ for the **unscaled** cubic:
$$
 \sqrt T\,\min(3\ell^{3/2},\,\ell^{(3-\beta)/2})\le\ell.       \tag{7}
$$

Suppose now $\ell\ge19/20$. For $M\le5/6$, use $\beta<19/7$ (since $3^{12}>2^{19}$) to get
$$
 M^{3-\beta}\le(5/6)^{2/7}<19/20.
$$
On $[5/6,\sqrt{19/20}]$, $P$ has maximum at an endpoint since its derivative has sign $m-2\sqrt{1-m^2}$ there. Both $P(5/6)=(125+22\sqrt{11})/216$ and
$P(\sqrt{19/20})=(19\sqrt{19}+2)/(20\sqrt{20})$
are less than $19/20$. Finally $P(m)\le m^2$ from $\sqrt{19/20}$ to one. Indeed this requires
$4(1-m)(1+m)^3\le m^4$
for $m<1$, true at the left endpoint by the preceding check, with the left side decreasing and the right side increasing. This proves (3).

## 5. Two obstructions and scope

**The exponent two cannot replace $\beta$ in (1).** In partner order $BCD$ take the four even strings $e_0=000,e_1=011,e_2=101,e_3=110$, with $\bar e$ the bitwise complement. Put $\omega=\exp(2\pi i/3)$ and take
$$
 \psi=\tfrac12 |0,e_0\rangle+
 \sum_{a=1}^3\left(\tfrac1{\sqrt{12}}|0,e_a\rangle+
 \tfrac{\omega^a}{\sqrt6}|1,\bar e_a\rangle\right).
$$
The focus is balanced. For any discarded partner and bra $(s,t)$, the modulus of the determinant in §1 is $|s|^4/(6\sqrt3)$. To check, the pole at outcome 0 contributes the four-fold product $4(1/2)(1/\sqrt{12})(1/6)$ in modulus, and the other pole gives zero. The mixed coefficient of $s^2t^2$ vanishes since the three nonzero complementary products are proportional to $1,\omega,\omega^2$, with both sum and sum of squares zero. Odd powers are absent by parity.

Every pure ensemble is obtained by a frame of bras on the discarded system (equivalently factor the same positive matrix into columns, padding with zero columns as necessary). Thus $\sum |s|^2=1$ and every ensemble has the same cost. This gives $R_i^2=2/(3\sqrt3)$ for all three, so the sum is $2/\sqrt3>1$. This is an application of the one-root calculation, within the parity class of #16306. It forces any universal norm exponent to be at least $2\log3/\log(3\sqrt3/2)=2.3013\ldots$.

**A tempting local estimate fails.** For a fixed pair $Ai$ let $s_1\ge\cdots\ge s_4$ be the four spin-flip square roots of the question, $b=\sum s_a,\ D=s_1+s_2-s_3-s_4$. The putative bound
$$
 R_j^3+R_k^3\le b(D^2-C_i^2)
$$
is false. In homogeneous units take $\eta=1/4,\ c=1/2$ and the symmetric matrix on $jk$ in binary order
$$
 X=\begin{pmatrix}
 1-\eta&0&0&\sqrt\eta\\
 0&c&0&0\\0&0&c&0\\
 \sqrt\eta&0&0&0
 \end{pmatrix}.
$$
It occurs as the spin-flip bilinear matrix of the four $Ai$ columns. Indeed take a Takagi factorization $X=U^{\mathsf T}\operatorname{diag}(1,c,c,\eta)U$. The corner block has eigenvalues $1,-\eta$. Choose a unitary $V$ with $V^{\mathsf T}(Y\otimes Y)V=I$, and take amplitude matrix $V\operatorname{diag}(1,\sqrt c,\sqrt c,\sqrt\eta)U$ across $Ai|jk$. Its squared norm is $b=1+2c+\eta=9/4$ and the column spin-flip singular values give precisely the four numbers above by Wootters' construction.

Contracting either $j$ or $k$ by $(s,t)$ gives a restricted two-by-two spin-flip matrix with diagonal $((1-\eta)s^2+ct^2,cs^2)$ and off-diagonal $\sqrt\eta st$. Its determinant is $c(1-\eta)s^4$ as $c^2=\eta$. Thus before normalization both squared roofs are $3/2$ by the frame argument. Here $D=3/4$, $C_i=0$. After normalization each roof is divided by $b$ and both sides of the trial inequality by $b^3$. The inequality fails since $2(3/2)^{3/2}>(9/4)(3/4)^2$. This refutes only the auxiliary local bound.

The common-basis estimate uses a different mechanism. It loses phase and spinor alignment information in (4). For example, the scalar relaxation permits $u_i=2/3$ for all three, with $\ell=4/9$ consistent with the maximum bound. The cube sum would be $8/9$. No assertion is made that such joint data are realizable. A proof of the full conjecture requires more control than (1) and the maximum estimate supply.
