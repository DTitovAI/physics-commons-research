# Four bits with a purity correction for the IFJK quadruple

**Theorem.** In [PC-91617](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871), for every density operator on $\mathbb C^4$ and all five unit phases,
$$
H_I+H_F+H_J+H_K\ \ge\ 4+\left(1+\frac1{\ln 2}\right)(1-\operatorname{Tr}\rho^2).
$$
The constant four is sharp. No optimality of the purity coefficient is claimed. At $a=b=c=d=e=1$ the state $(1,-1,-1,-1)^T/2$ gives $(2,2,0,0)$.

The conclusion still holds if the first two columns of $F$ are replaced by $(1,1,\pm\alpha,\pm\alpha)^T/2$ with correlated signs and an independent sixth unit phase $\alpha$. The original problem has $\alpha=1$.

**Prior work and contribution.** Conjecture 4.3 of [S. Scacchetti](https://arxiv.org/abs/2612.00039) asks for the constant four. We use his vertex coordinates (18)–(20) and Lemma 2.6. [Seven Bits for Five Mutually Unbiased Bases in Dimension Four, Appendix C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex) already proves four bits at all angles. [Section 4a](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/seven.tex) treats a purity gain above the higher minima for mutually unbiased bases. Here no mutual unbiasedness beyond that inherent in the displayed matrices is required.

[Yaolong Shen, submission 16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058) also proves the four-bit statement and gives an equality test. The reductions have related binary observables and reach the same scalar inequality. [Shen, Sections 4–5](https://github.com/Brandon3555-ops/pc91617-four-bits/blob/b7597e3ec579a7669be24db66f3c74e44335de69/proof.md) use rays and a subdivided triangle. Sections 3–4 here use conditional expectations on a single cube. [Submission 16068](https://github.com/OpenRSI-Foundation/physics-commons/issues/16068) estimates a [gap depending on the phases](https://github.com/gitchw/physics-commons-contributions/blob/bafeea1f4b1666c656efad54eb7bcb38b8837c93/pc91617/proof.md).

The contribution here is the uniform mixed-state correction in Section 5, obtained by coupling complementary principal minors, and the six-phase scope. For example when the five phases are all $i$ the four-bit minimum is attained by the fourth column $(1,-1,-i,i)^T/2$ of $F$, with entropies $(2,0,1,1)$. A phase-only correction then vanishes. For purity $1/2$ our bound exceeds $5.2213$ bits at those very phases. We make no claim that the two corrections can simply be added.

## 1. Two binary inequalities

Write $h(s)=h_2((1+s)/2)$ for the entropy in bits of a sign with mean $s$ and $f(s)=h(\sqrt{1-s^2})$. For $|s|\le 1$,
$$
h(s)=1-\sum_{j\ge1}\frac{s^{2j}}{2\ln(2)\,j(2j-1)}\ge 1-s^2.
$$
This follows by integrating the power series of $h'$ and taking the continuous limit at 1, where the positive coefficients sum to 1. In particular $f(s)\ge s^2$. The even function $f$ is convex. With $v=\sqrt{1-s^2}$, its second derivative is $(\operatorname{atanh}v-v)/(v^3\ln 2)$ away from 0 and the endpoints, and $f'(0)=0$.

For two possibly vector-valued amplitudes $l,m$ write $P=\|l\|^2+\|m\|^2$. A two-way split of $P$ with difference $\Delta$ contributes $P h(\Delta/P)$ to the conditional entropy. If $\Delta^2+L^2\le P^2$, this is at least $P f(L/P)$. For two pairs of total mass 1 the conditional contributions therefore sum to at least $f(L_1+L_2)$ by convexity. Zero masses contribute zero, with $L=0$.

## 2. From the five phases to three real moments

Purify the input and write the resulting unit vector as $V(A,B,C,D)^T$ with four auxiliary vectors $A,B,C,D$ and
$$
V=\tfrac12\begin{pmatrix}
1&1&1&1\\-1&1&1&-1\\-1&-1&1&1\\-1&1&-1&1
\end{pmatrix}.
$$
Outcome probabilities are squared norms of auxiliary vectors. Put $[L,M]=2\operatorname{Re}\langle L,M\rangle$, and use $|L|$ for a vector norm. Define
$$
x=[A,B]+[C,D],\qquad y=[A,C]+[B,D],\qquad
z=[A,D]+[B,C],\quad w=[B,C]-[A,D],
$$
$$
p=|A|^2+|C|^2-|B|^2-|D|^2,\quad
q=|A|^2+|B|^2-|C|^2-|D|^2,\quad
r=|A|^2+|D|^2-|B|^2-|C|^2 .
$$
The four rows of $V$ give the probabilities of two signs $X,Y$ in the order $(++),(--),(+-),(-+)$. Their means are $x,y$, and $\mathbb E[XY]=z$.

For $J$ the first and last two amplitudes separately mix $(A,B)$ and $(C,D)$. Up to swaps these pair outputs are
$$
\frac{l+m\ \pm\ \omega(l-m)}{2},\qquad |\omega|=1 .
$$
Indeed the first two inputs enter through $A+B$ and $B-A$ with phase $\bar b$, and the last two through $C+D$ and $C-D$ with phase $\bar c$. The same multiplication for $K$ gives $A+C,C-A$ and $B+D,B-D$ with phases $\bar d,\bar e$. Thus $|\Delta|\le \|l+m\|\|l-m\|$, whose square is $P^2-[l,m]^2$. Including the entropy of the coarse choice of pair gives
$$
H_J\ge h(q)+f(x),\qquad H_K\ge h(p)+f(y).
$$

For $F$, use the pairs
$$
(l_1,m_1)=((D-A)/\sqrt2,(B+C)/\sqrt2),\qquad
(l_2,m_2)=((A+D)/\sqrt2,(C-B)/\sqrt2).
$$
Directly from $F^\dagger V$ the first pair of outputs is $(m_1\pm\bar\alpha l_1)/\sqrt2$, the second $(l_2\pm\bar a m_2)/\sqrt2$. Now $|\Delta_i|\le 2\|l_i\|\|m_i\|$, so $L_i=|l_i|^2-|m_i|^2$ works. The pair masses have difference $w$ and $L_1+L_2=r$. Hence $H_F\ge h(w)+f(r)$.

The cancellation which makes these three estimates useful is
$$
p^2+q^2+w^2+z^2
=2\big((|A|^2-|D|^2)^2+[A,D]^2+(|B|^2-|C|^2)^2+[B,C]^2\big)
\le 1+r^2 .
$$
Each squared bracket is bounded by four times the product of the squared moduli. Consequently
$$
H_J+H_K+H_F\ \ge\ 3-p^2-q^2-w^2+r^2+f(x)+f(y)
\ \ge\ 2+z^2+f(x)+f(y).
$$
Sections 3–4 finish the four-bit estimate for these arbitrary vectors. Section 5 accounts for discarded terms to prove the strengthened theorem.

## 3. A classical inequality for two signs

**Lemma.** For arbitrary signs $X,Y$ with the moments above,
$$
H(X,Y)+f(x)+f(y)+z^2\ge 2.
$$

Flip $Y$ if necessary so that $z=t\in[0,1]$. This preserves all the terms. Let $u,v$ be the conditional means of $X$ given $XY=+1,-1$, respectively, with an arbitrary choice in $[-1,1]$ on any null event. Set
$$
a_0=(1+t)u/2,\quad b_0=(1-t)v/2,\quad U=u^2,\quad W=v^2.
$$
Then $x=a_0+b_0$, $y=a_0-b_0$. By the chain rule,
$$
H(X,Y)=h(t)+\tfrac{1+t}{2}h(u)+\tfrac{1-t}{2}h(v)
\ge h(t)+1-\tfrac{1+t}{2}U-\tfrac{1-t}{2}W .
$$

For a certificate with small integer data put
$$
(T_0,\ldots,T_6)=(1000,278,158,110,84,68,57),\qquad
B(s)=\frac{s}{1000}\sum_{j=0}^6T_j(1-s)^j.
$$
We have $f(x)\ge B(x^2)$. Indeed if $c_j=1/(2\ln(2)\,j(2j-1))$, the identity $1-\sum_{j\ge1}c_j(1-s)^j=s\sum_{j\ge0}(1-s)^j\sum_{i>j}c_i$ follows by summing geometric series for $0<s\le1$. At $s=0$ the bound follows directly. All tails are nonnegative. Each of the first seven tails is at least $T_j/1000$, as can be checked with $\ln 2>2\sum_{i=0}^3 3^{-(2i+1)}/(2i+1)=53056/76545$.

Use this bound also on $h(t)=f(\sqrt{1-t^2})$. It now suffices to show that on the unit cube
$$
P(U,W,t)=B((a_0+b_0)^2)+B((a_0-b_0)^2)
+B(1-t^2)-(1-t^2)-\tfrac{1+t}{2}U-\tfrac{1-t}{2}W\ \ge\ 0.
$$
Both signs of $b_0$ occur, leaving only even powers of $a_0,b_0$. Thus $P$ is a polynomial of separate degrees at most $(7,7,14)$.

## 4. Finite rational certificate

For a direct check let $b_k=\sum_{j=k-1}^{6}(-1)^{k-1}\binom{j}{k-1}T_j$ for $1\le k\le7$. In $1000P$ the first two terms expand to
$$
\sum_{k=1}^{7}\frac{2b_k}{4^k}
\sum_{i=0}^k \binom{2k}{2i}
(1+t)^{2i}(1-t)^{2k-2i} U^i W^{k-i}.
$$
Add $(1-t^2)\sum_{j=1}^6 T_j t^{2j}-500((1+t)U+(1-t)W)$ and divide by 1000. Denote the power coefficients by $p_{ijh}$. The Bernstein coefficients in degrees $(7,7,14)$ are
$$
c_{abc}=\sum_{i=0}^a\sum_{j=0}^b\sum_{h=0}^c p_{ijh}
\frac{\binom ai\binom bj\binom ch}{\binom7i\binom7j\binom{14}h}.
$$
This conversion follows by expanding $s^i$ as the binomial expectation of $\binom{K}{i}/\binom{d}{i}$ for $K\sim\mathrm{Bin}(d,s)$, in each coordinate.

The exact finite check in [check.py](check.py) gives 948 positive coefficients, the smallest $139/45500$. The remaining twelve are zero at
$$
(0,0,0),(0,0,1),(7,7,0),(7,7,1),\quad (0,b,14)\quad(0\le b\le7).
$$
The calculation uses integers and rational numbers only. For reproduction, form the power array from the two displays above, then for each of its three axes of degree $d$ replace every line $(v_i)$ simultaneously by $(\sum_{i\le k}\binom{k}{i}v_i/\binom{d}{i})_{k=0}^d$. The Bernstein basis functions are nonnegative on the closed cube. This proves the lemma, including deterministic signs. Combining it with Section 2 proves four bits, with the nonnegative $P(U,W,t)$ still available as a remainder.

## 5. Quantitative gap for arbitrary mixed inputs

For auxiliary vectors set
$$
D(l,m)=\|l\wedge m\|^2=\|l\|^2\|m\|^2-|\langle l,m\rangle|^2,\qquad
P_{lm}=\|l\|^2+\|m\|^2 .
$$
Use the exterior product over $\mathbb C$ with the induced norm. Take $D/P_{lm}=0$ on a zero branch. We keep three previously discarded contributions.

* For $J,K$ the difference in Section 2 satisfies
$$
\Delta^2\le |\langle l+m,l-m\rangle|^2
=P_{lm}^2-[l,m]^2-4D(l,m).
$$
The function $\psi(s)=h(\sqrt{1-s})$ on $[0,1]$ has slope at least $1/(2\ln 2)$ by the entropy series. Thus each conditional term $P_{lm} f([l,m]/P_{lm})$ can be increased by $\gamma D(l,m)/P_{lm}$ with $\gamma=2/\ln 2$. The convexity step for the $f$ terms is unchanged.
* For $F$, $\Delta_i^2\le 4|\langle l_i,m_i\rangle|^2=P_{l_i m_i}^2-L_i^2-4D(l_i,m_i)$. Directly use $h(s)\ge 1-s^2$. The two contributions sum to at least $r^2+4\sum_i D(l_i,m_i)/P_{l_i m_i}$ by weighted Cauchy–Schwarz on the $L_i$. Here the comparison is with the $r^2$ used in the last bound in Section 2.
* The difference $1+r^2-p^2-q^2-w^2-z^2$ is at least $8Z$ where $Z=D(A,D)+D(B,C)$. This follows from the displayed cancellation in Section 2, using $(\operatorname{Re}\langle L,M\rangle)^2\le|\langle L,M\rangle|^2$.

To combine the first two gains, write
$$
U_1=A\wedge B,\quad V_1=D\wedge C,\qquad
U_2=A\wedge C,\quad V_2=D\wedge B,
$$
$$
S=\sum_{i=1}^2(\|U_i\|^2+\|V_i\|^2),\qquad
T=\sum_{i=1}^2\|U_i-V_i\|^2.
$$
The two masses in each of $J,K$ sum to 1. Thus the sum of the four $D/P_{lm}$ is at least $S$, and also at least
$$
\sum_i(\|U_i\|+\|V_i\|)^2\ \ge\ \sum_i\|U_i+V_i\|^2=2S-T .
$$
For $F$ the two exterior products are $-((U_1-V_1)+(U_2-V_2))/2$ and $((U_2-V_2)-(U_1-V_1))/2$. Their squared norms sum to $T/2$, so the $F$ gain alone is at least $2T$.

The total increase over the four-bit estimate is therefore at least
$$
\gamma\max(S,2S-T)+2T+8Z
\ \ge\ (\gamma+2)(S+Z).
$$
Indeed, use the first argument of the maximum when $T\ge S$, the second otherwise, and $2<\gamma<6$. Finally $S+Z$ is the sum of all six principal minors of order two of the input in vertex coordinates, so $2(S+Z)=1-\operatorname{Tr}\rho^2$. This proves the theorem. In fact the nonnegative polynomial from Section 3 can be added to the right-hand side as well.
