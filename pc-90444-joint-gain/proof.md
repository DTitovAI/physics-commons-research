# Strict superadditivity of the regularized zero-error PPT distillation rate

Denis Titov · Independent researcher · PC-90444

## 1. Result

Use the support-projector convention of [PC-90444](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90444). The superscript $\Gamma$ transposes Bob, also for products with all Alice systems grouped together. Define
$$
 W(P)=\min_{P\le E\le I}\|E^\Gamma\|_\infty,\qquad
 M(P)=\min_{R\ge P}\|R^\Gamma\|_\infty,\qquad
 D_0(P)=\lim_{n\to\infty}-n^{-1}\log_2 W(P^{\otimes n}).
$$
Here $W=W_0$ and $D_0$ denotes the regularized zero-error rate under completely PPT-preserving operations. The integer output is $\lfloor 1/W(P^{\otimes n})\rfloor$, which costs less than one bit before division by $n$. See [Regula et al., Lemma 21](https://arxiv.org/abs/1906.01648) and [Zhu and Wang, Section 2](https://arxiv.org/abs/2608.12135v1). We use $M$ in the convention of [Wang and Duan](https://arxiv.org/abs/1605.00348).

Let $\sqrt2-1<h<1$ and put
$$
 b=(1+h)^2+2,\quad p=(1+h)^2/b,\quad q=2/b,\quad
 a=1/(1+h^2),\quad w=(1+h)/(2+h),\quad m=q(1+h^2).
$$
On two qutrits take the rank-two projection $P$ onto the orthonormal vectors
$$
 u_j=\sqrt p\,|0j\rangle+\sqrt q\,|j0\rangle,\qquad j=1,2.
$$
On two additional qubits put $Q=|\psi\rangle\langle\psi|$ with $\psi=\sqrt a(|00\rangle+h|11\rangle)$.

**Theorem.** For every positive integer $n$,
$$
 W(P^{\otimes n})=w^n,\qquad M(P^{\otimes n})=m^n,\qquad
 W(Q^{\otimes n})=a^n,\qquad W((P\otimes Q)^{\otimes n})=q^n.
$$
Thus every density matrix with support exactly $P$, for example $P/2$, paired with the indicated pure state, exhibits
$$
 D_0(P\otimes Q)-D_0(P)-D_0(Q)=\log_2(w/m)>0.                       \tag{1}
$$
In particular this rules out every **additive** formula for the rate on arbitrary inputs. It does not rule out a polynomial-time nonadditive formula. The question of an efficient characterization in full generality remains open.

## 2. Two lower tests and a rectangular class

For any $P\le E\le I$ we have $EP=P$ by positivity of $I-E$. Indeed, $P(I-E)P=0$ gives $(I-E)^{1/2}P=0$. For any $PT=T$, $\operatorname{Tr}T=1$, trace duality gives
$$
 1=\operatorname{Tr}(ET)=\operatorname{Tr}(E^\Gamma T^\Gamma)
 \le \|E^\Gamma\|_\infty\|T^\Gamma\|_1 .
$$
This is the one-sided witness of [Zhu and Wang, Lemma 2.1 and Theorem 2.2](https://arxiv.org/abs/2608.12135v1). A second test, valid even for $R\ge P$, uses any positive $H\ne0$:
$$
 \operatorname{Tr}(PH)\le\operatorname{Tr}(RH)\le\|R^\Gamma\|_\infty\|H^\Gamma\|_1.
$$
Each test separately tensorizes by multiplicativity of trace norm. Feasible effects also tensorize. A product of witnesses of different types is **not** assumed to work.

Here is a general exact evaluation. Use disjoint nonempty label sets $L,R$ on both local factors and a number $0<r_{ij}\le1$ on every ordered pair $i\in L,j\in R$. Let $P_B$ project onto the span of the mutually orthogonal vectors $|ij\rangle+r_{ij}|ji\rangle$. Form the rectangular matrix $B_{ij}=1/r_{ij}$, put $s=\|B\|_\infty$ (largest singular value), and $p_*=\max(1+r_{ij}^2)^{-1}$. Then
$$
 W(P_B^{\otimes n})=\left[\max\{p_*,s/(1+s)\}\right]^n.              \tag{2}
$$

Indeed put $v=\max\{p_*,s/(1+s)\}$. On each ordered plane $|ij\rangle,|ji\rangle$ use the effect
$$
 E_{ij}=I-(1-v)
 \begin{pmatrix}1&-1/r_{ij}\\-1/r_{ij}&1/r_{ij}^2\end{pmatrix}.
$$
It fixes the designated ray and has other eigenvalue $1-(1-v)(1+r_{ij}^{-2})\in[0,1]$. Its two diagonal entries are nonnegative and at most $v$. Use zero on the remaining space. The transpose keeps those populations and puts all coherences into the off-diagonal rectangle $(1-v)B$ and its adjoint on the diagonal rays. Thus the norm is $v$. For the converse, a product basis vector at maximum $p_*$ gives the second lower test with ratio $p_*$. Choose nonnegative unit singular vectors $l,r$ with $l^TBr=s$ (absolute values preserve or improve the bilinear objective). Write $x_{ij}=l_i B_{ij}r_j/s$. Then
$$
 T=\sum_{ij} x_{ij}(|ij\rangle+r_{ij}|ji\rangle)\langle ij|
$$
has trace one and range in $P_B$. Its transpose is the direct sum of positive diagonal masses of trace one and a one-way rectangular block $rl^T/s$ with zeros elsewhere. Its trace norm is $1+1/s$. Taking the stronger lower test on all copies proves (2).

For our two-edge star, $s=1+h$ and $w-p=(1-h^2)/(b(2+h))>0$. The first assertion follows. For $Q$ its own transpose has norm $a$ by its Schmidt coefficients, and the product test $|00\rangle$ attains $a$.

## 3. The relaxed optimum

On a star plane in the order $|0j\rangle,|j0\rangle$ introduce
$$
 V=\frac1b\begin{pmatrix}
 (1-h)^2&-\sqrt2 h(1-h)\\
 -\sqrt2 h(1-h)&2h^2
 \end{pmatrix},\qquad
 P_j+V=\begin{pmatrix}m&m/\sqrt2\\m/\sqrt2&m\end{pmatrix}.
$$
Here $P_j=|u_j\rangle\langle u_j|$ on that plane. Let $V_\Sigma$ be the direct sum of the two copies of $V$, zero elsewhere. Each $V$ is positive of rank one. Therefore $P+V_\Sigma$ is a feasible majorant. Its transpose has norm $m$ because the two equal coherences form a row of length $m$ in the central block.

For a matching lower test let $H$ be the sum of the two positive rank-one operators $|v_j\rangle\langle v_j|$, with $v_j=\sqrt2 h|0j\rangle+(1-h)|j0\rangle$. Then $V_\Sigma H=0$. In $H^\Gamma$ the four populations are nonnegative. Its central block is a positive scalar multiple of the central block of $(P+V_\Sigma)^\Gamma$, whose two nonzero eigenvalues are $m,-m$. Consequently
$$
 \operatorname{Tr}(PH)=\operatorname{Tr}((P+V_\Sigma)H)=m\|H^\Gamma\|_1 .
$$
The second lower test proves the asserted $M$ formula on all powers. It also gives $W((P\otimes Q)^{\otimes n})\ge (ma)^n=q^n$ by using $(H\otimes |00\rangle\langle00|)^{\otimes n}$.

## 4. A joint exact effect

Set $\phi=\sqrt a(h|00\rangle-|11\rangle)$ and $Z=V_\Sigma/h^2$. Then $0\le Z\le I$ since on either plane its nonzero eigenvalue is
$$
 \frac{(1-h)^2+2h^2}{bh^2}\le1,
 \qquad bh^2-(1-h)^2-2h^2=(1+h^2)(h^2+2h-1)\ge0.
$$
As $\phi\perp\psi$, the effect
$$
 E=P\otimes Q+Z\otimes|\phi\rangle\langle\phi|
$$
lies between $P\otimes Q$ and identity. There is no need for orthogonality of $Z$ and $P$ on the first factor.

Transposing Bob and splitting the ancilla rays $00,11,(01,10)$ gives blocks
$$
 a(P+h^2Z)^\Gamma,\quad a(h^2P+Z)^\Gamma,\quad
 a\begin{pmatrix}0&h(P-Z)^\Gamma\\h(P-Z)^\Gamma&0\end{pmatrix}.
$$
If a Hermitian operator has a real repeated star block with entries $A,B$ on the diagonal and off-diagonal $C$, and zero elsewhere, the norm after transpose is $\max\{|A|,|B|,\sqrt2|C|\}$. For $P$ the three signed quantities in units of $1/b$ are $((1+h)^2,2,2(1+h))$. For $Z$ they are $((1-h)^2/h^2,2,-2(1-h)/h)$. We check the common upper bound $bm=2(1+h^2)$ before multiplying by $a$.

* $P+h^2Z=P+V_\Sigma$ attains $m$.
* For $h^2P+Z$ the first diagonal fits since $(1-h)^2/h^2\le(1+h)^2$, by $h^2+2h\ge1$. In fact the slack is $(1-h^2)((1+h)^2-(1-h)^2/h^2)$. The second diagonal attains the bound. The signed third entry divided by two is $h^2(1+h)-(1-h)/h$. The upper inequality follows from $h^3\le1$. The lower inequality follows from $h^4+2h^3+2h-1=(1+h^2)(h^2+2h-1)\ge0$.
* For $h(P-Z)$ the first diagonal is between zero and $(1+h)^2\le2(1+h^2)$. The second vanishes. The third is $2h(1+h)+2(1-h)=2(1+h^2)$.

Thus $\|E^\Gamma\|_\infty=am=q$. Tensoring closes the converse at every blocklength. Finally
$$
 w-m=\frac{(1-h)(h^2+2h-1)}{(2+h)b}>0.
$$
The strict gap in (1) survives the integer truncation in the asymptotic rate.

## 5. A complex rational input

At $h=9/10$, $p=361/561$, $q=200/561$, $m=362/561$, $w=19/29$, $a=100/181$. The gap is exactly $\log_2(10659/10498)$ bits per input pair. Equivalently, the one-copy support vectors may be taken proportional to $19|0j\rangle+(10+10i)|j0\rangle$ by applying a diagonal phase to Alice. Both support projectors now have rational real and imaginary parts. Local unitaries preserve the partial-transpose norms, with conjugation of the second unitary. The auxiliary resource is consumed. This is a gain over the **sum of the two separate asymptotic rates**, not a catalytic protocol.
