# An additive 0.03-bit bound for binary quantum information combining

## 1. Result

This is a partial answer to [PC-90437](https://github.com/OpenRSI-Foundation/physics-commons/issues/3561) and [Hirche–Reeb, Conjecture VII.2](https://arxiv.org/abs/1706.09752). For independent uniform binary inputs let the two pairs of conditional density operators be $S\pm D$ and $T\pm E$. Denote the channels by $A,B$, and use $C$ for their parity channel, whose pair is $S\otimes T\pm D\otimes E$. Let $I_A,I_B,I_C$ be the three Holevo informations in bits. Set $s_A=1-I_A$, $s_B=1-I_B$.

**Theorem.** In arbitrary finite dimensions, including rank-deficient states,
$$ I_C\ge I_A I_B-\frac{3}{25}\min\{I_A I_B,s_A s_B\}. \tag{1}$$
In particular
$$ H(X_1\oplus X_2\mid B_1 B_2)\le s_A+s_B-s_A s_B+0.03.$$
At $s_A=s_B=1/2$ this gives $0.78$ in place of the trivial ceiling $1$, compared with the conjectured $0.75$. This is a bound on the *possible* deficit. There is no claim of an actual violation.

**Exact subclasses.** Define $M_A=\operatorname{Tr}D\,\mathrm d(\log)_S[D]$ with natural logarithm on the support of $S$, and analogously for $B$. The conjecture $I_C\ge I_A I_B$ holds if
$$ I_A I_B\le \frac{M_A M_B}{2\ln 2}. \tag{2}$$
A simple sufficient condition for (2) is
$$\|S^{-1/2}DS^{-1/2}\|_{\rm op},\quad
\|T^{-1/2}ET^{-1/2}\|_{\rm op}\le 4/5.$$
The same exact conclusion holds if the dual pair satisfies (2). The criteria require no commutation or signal-rank restriction. For example, take $S=\operatorname{diag}(3/5,2/5)$ and $D=X/4$ with $X$ the Pauli flip, on both sides. The relative norm is $5/(4\sqrt6)$ and the signal is invertible. The average and signal do not commute, so there is no decomposition into common one-dimensional blocks and the whole qubit is not a rank-one signal block.

The proof uses a common integration parameter for two entropy Hessians, an operator comparison at a product of biases, and a two-point lower quadrature for the information. We use only finite-dimensional matrices. Both conditional states vanish on the kernel of their average by positivity. Restrict to the two average supports from now on.

## 2. Normalized response

On the Hilbert space of matrices with Hilbert–Schmidt inner product, let
$$ \mathcal L_\delta(P)Y=\tfrac{1+\delta}{2}PY+\tfrac{1-\delta}{2}YP,\qquad
 g_\delta(P,D)=\langle D,\mathcal L_\delta(P)^{-1}D\rangle.$$
Here $P>0$, $D$ is Hermitian and $0\le\delta\le1$. Use
$$ f_A(t,\delta)=\frac{1-t^2}{2}\sum_{\epsilon=\pm1}g_\delta(S+\epsilon tD,D),
\qquad F_A(t)=\int_0^1 f_A(t,\delta)\,d\delta,\quad 0\le t<1.$$
Define the other responses in the same way. We have $M_A=F_A(0)$ and
$$ I_A=\int_0^1 F_A(t)\,\frac{dt}{(1+t)\ln 2}. \tag{3}$$
Indeed in a spectral basis of $P$ the weight on $|D_{ij}|^2$, averaged between the two orientations, is
$$ \frac{1}{p}\frac{1}{1-\delta^2 r^2},\qquad
 p=(p_i+p_j)/2,\quad r=(p_i-p_j)/(p_i+p_j).$$
Integrating in $\delta$ yields $(\log p_i-\log p_j)/(p_i-p_j)$, the divided difference for the differential of the matrix logarithm, with its continuous value on the diagonal. This also follows by differentiating the resolvent integral for $\log$. Thus $\int g_\delta(P,D)d\delta$ is the second derivative of $\operatorname{Tr}(P+tD)\log(P+tD)$ at zero. Integrating the second derivative with weight $1-t$ on each side gives (3). One may first integrate to $s<1$ with weight $s-t$, then use positivity and entropy continuity as $s\uparrow1$. The spectral formula also shows that $f_A(t,\delta)$ is nondecreasing in $\delta$.

For each fixed $\delta$ set $L=\mathcal L_\delta(S)$, $X=L^{-1/2}\mathcal L_\delta(D)L^{-1/2}$ and $\Omega=L^{1/2}I$. Then $-I\le X\le I$, $\|\Omega\|^2=\operatorname{Tr}S=1$ and $X\Omega=L^{-1/2}D$. Hence $f_A(t,\delta)$ is the expectation of $(1-t^2)a/(1-t^2a)$ under the spectral measure of $X^2$ at $\Omega$. Mixing over $\delta$ gives a probability law $\mu_A$ on $[0,1]$ with
$$
 F_A(t)=\int\frac{(1-t^2)a}{1-t^2a}\,d\mu_A(a),\quad
 I_A=\int a h(a)\,d\mu_A(a),\quad
 h(a)=\sum_{j\ge0}c_j a^j,\quad c_j=\frac{1}{(2j+1)(2j+2)\ln 2}. \tag{4}
$$
The last formula follows by the positive series in (3). In particular $\sum c_j=1$ by inserting $a=1$. If $-uS\le D\le uS$ then $|X|\le u I$, so $a\le u^2$ on this law.

## 3. The common parameter identity

For positive definite $P,Q$ and Hermitian $D,E$,
$$ \int_0^1 g_\delta(P\otimes Q,D\otimes E)\,d\delta
=\int_0^1 g_\delta(P,D)\,g_\delta(Q,E)\,d\delta. \tag{5}$$
Diagonalize $P,Q$ separately. Write $p,r$ as before and $q,v$ for the corresponding second pair. Average independently over both orientations, possible because the squared matrix entries are invariant under transposition. The two joint means are $pq(1\pm rv)$, with asymmetries $(r\pm v)/(1\pm rv)$. After integrating and removing the factor $1/(pq)$, the left side at these indices is
$$\tfrac12\left(\frac{\operatorname{atanh}r+\operatorname{atanh}v}{r+v}
+\frac{\operatorname{atanh}r-\operatorname{atanh}v}{r-v}\right)
=\int_0^1\frac{d\delta}{(1-\delta^2r^2)(1-\delta^2v^2)}$$
by partial fractions. All coincidences follow by continuity. Summing gives (5). The identity concerns integrals, not a rule for multiplying fixed-$\delta$ metrics.

## 4. Bias comparison

We prove
$$ F_C(t^2)\ \ge\ \int_0^1 f_A(t,\delta)f_B(t,\delta)\,d\delta\ \ge\ F_A(t)F_B(t). \tag{6}$$
The second inequality follows by integrating the product of differences at two independent split parameters, using the common monotonicity. For the first, (5) transforms the middle quantity into $(1-t^2)^2$ times the split integral of the quadratic form on $D\otimes E$ of the average of four inverses
$$\mathcal L_\delta((S+\epsilon tD)\otimes(T+\eta tE))^{-1}.$$
Fix $\delta$ and normalize the four operators before inversion by congruence with $\mathcal L_\delta(S\otimes T)^{-1/2}$. Denote the normalized coefficients of $D\otimes T,S\otimes E,D\otimes E$ by $X,Y,Z$ respectively. The operators become $I+\epsilon tX+\eta tY+\epsilon\eta t^2 Z$. At $t=1$ they are positive semidefinite. Therefore for $q=\pm1$,
$$ P=(I+qZ)/2,\quad R=(X+qY)/2,\quad 0\le P\le I,\quad -P\le R\le P.$$
For signs with $\epsilon\eta=q$ set $K=I+qt^2 Z=(1+t^2)P+(1-t^2)(I-P)$. The average of the inverses of $K\pm2tR$ equals
$$(K-4t^2 R K^{-1}R)^{-1}.$$
This follows by diagonalizing $K^{-1/2}R K^{-1/2}$. Write $R=P^{1/2}J P^{1/2}$ with a Hermitian contraction $J$ on the support, extended by zero. This is valid since both $P\pm R$ vanish on the kernel of $P$. As $P^{1/2}K^{-1}P^{1/2}\le I/(1+t^2)$,
$$ R K^{-1}R\le P/(1+t^2),\qquad
 K-4t^2 R K^{-1}R\ge\frac{1-t^2}{1+t^2}(I-qt^2 Z).$$
Invert, average over $q$ (which removes the sign reversal), and undo the normalization of the inverses. Multiplying by $(1-t^2)^2$ leaves the factor $1-t^4$ required by $F_C(t^2)$. This proves (6). At zero the first inequality is equality.

By (4) and (6), $I_C\ge c_0 M_C\ge c_0 M_A M_B$, proving (2). A stronger input-only test replaces $M_A M_B$ on the right of (2) by the common integral in (6) at zero.

## 5. Two-point lower quadrature

Use $w=29/50$, $v=8/25$, $u=3/4$. For any channel $J$,
$$ I_J\ge w F_J(0)+v F_J(u). \tag{7}$$
By (4) it suffices to compare the coefficients of $a^{j+1}$. The right hand coefficients are $w[j=0]+v(1-u^2)u^{2j}$. Direct substitution with $\ln2<694/1000$ proves the comparison for $0\le j\le3$. For $j\ge3$, $c_{j+1}/c_j\ge56/90>u^2$. This proves (7) including the endpoints.

Apply (7) to $C$ and use (6) at $0$ and $\sqrt{u}$. Integrating under $\mu_A\otimes\mu_B$ yields
$$ I_C\ge\int ab\left(w+\frac{v}{(4-3a)(4-3b)}\right)d\mu_A(a)d\mu_B(b).$$
The following rational inequality is the quantitative step:
$$ w+\frac{v}{(4-3a)(4-3b)}\ \ge\ \frac{22}{25}\,h(a)h(b),\qquad 0\le a,b\le1. \tag{8}$$

**Certificate for (8).** Let $c'_j=1000/[693(2j+1)(2j+2)]$ for $0\le j<8$ and $c'_8=1-\sum_{j<8}c'_j>0$. Put $H(a)=\sum_{j=0}^8 c'_j a^j$. Since $\ln 2>693/1000$, moving the tail of the series to index 8 and increasing its lower coefficients at the expense of that index gives $h(a)\le H(a)$. Both rational logarithm bounds follow by summing the first five terms of $2\operatorname{atanh}(1/3)$ and bounding the tail geometrically.

Set $d_j=4c'_j-3c'_{j-1}$ using zero outside $[0,8]$. In the Bernstein basis $\binom{16}{i}a^i(1-a)^{16-i}$ the coefficients of $(4-3a)H(a)$ and $4-3a$ are respectively
$$ e_i=\sum_{j=0}^{\min(i,9)}d_j\binom{i}{j}/\binom{16}{j},
\qquad b_i=4-3i/16.$$
This uses the binomial moments of order $j$. Multiplying (8) with $h$ replaced by $H$ by both positive denominators, the difference has tensor Bernstein coefficients
$$ w b_i b_l+v-(22/25)e_i e_l,\qquad i,l=0,\ldots,16.$$
Their minimum is $44751661/17708090400>0$ at $(11,16)$ and its interchange. The 289 rational comparisons are reproduced by the first part of **check.py**. Positivity of the basis proves (8). The same certificate verifies $H(16/25)^2<1000/(2\cdot694)$, proving the sufficient norm criterion in Section 1 by (4).

## 6. Duality and the remaining gap

Now (8) gives $I_C\ge(22/25)I_A I_B$. For the binary dual channels $A^\perp,B^\perp$ and their parity channel $C'$ one has $I_{A^\perp}=1-I_A$, $I_{B^\perp}=1-I_B$ and
$$ I_C-I_A I_B=I_{C'}-(1-I_A)(1-I_B)$$
by [Hirche–Reeb, Section IV.A, equations (43)–(46)](https://arxiv.org/abs/1706.09752). These identities apply also to nonsymmetric binary channels. For clarity, a dual is obtained by purifying each signal state, appending its orthogonal input label, taking equal superpositions with signs $+$ and $-$, and tracing out the original receiver. Thus these are finite-dimensional pairs to which the same argument applies. Use the multiplicative estimate again on the dual pair to obtain (1), and (2) on the dual pair to obtain its exact criterion. Finally $\min(I_A I_B,s_A s_B)\le\sqrt{I_A s_A I_B s_B}\le1/4$.

**What remains.** Equation (6) compares the output at $t^2$ with inputs at $t$. If the output argument could be increased to $t$ while retaining the product lower bound, (3) and positive association of the two decreasing functions of $t$ would give the conjecture. This replacement is not justified by monotonicity. For instance on the law in (4) with a single $a$ strictly between 0 and 1 and the other channel perfectly informative, the bound using input argument $\sqrt t$ is strictly below the desired integrand. This illustrates a loss in that method, not a counterexample. The uniform constant in (1) is not asserted optimal.

## 7. Relation to earlier results

The source is the [question of Qingyun Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/3561) based on [Hirche and Reeb](https://arxiv.org/abs/1706.09752). [Hirche, Guan and Tomamichel](https://arxiv.org/abs/2305.02589) give results at other entropy orders. [Henry](https://doi.org/10.5281/zenodo.23925454) proves the sharp estimate for structured classes using all-even-order trace comparison and a positive moment expansion. The present argument also uses positive moments, but compares the two Hessians through (5)–(6) and uses a finite quadrature. It gives a uniform approximation and different sufficient conditions at von Neumann order, without resolving Conjecture VII.2 in full.
