# Finite fermion blocks at the first size above hopping range

Denis Titov · PC-91025 · partial result

## 1. Statement

Write $k$ for the least strictly positive Fourier frequency with a nonzero coefficient in the indicator of the half-filled sea $E$. For every $N>R\ge2$ the comparison
$$
 S_N(E)\le S_N(E_*),\qquad E_*=\{\theta:\sin(R\theta)>0\}
$$
holds under either hypothesis below.

1. $N=R+1$, with **no restriction** on the Fourier coefficients.
2. $N\le 2R$ and $N\le 4k$.

In both cases only rotations modulo null sets give equality. Thus even a nonzero first harmonic is covered for every $R$ in the first case. The second case includes arbitrarily many unit singular directions. For example, take $k\ge 2$, $N=4k$, $R=2k$ and $B=z^k((z-a)/(1-az))^k$ for $0<a<1$. The sea where $\Re B>0$ has $2k$ arcs, half measure by the mean value property applied to the harmonic extension of the semicircle sign composed with $B$, and first harmonic index $k$.

The [question by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153) concerns every finite $N>R$. Their [note](https://github.com/DelicateNorman/fermi-block-entropy/blob/bc0b894c7cba5ba9a27c1be3512788ffd946a5f3/proof.pdf) includes a large-$N$ comparison for fixed $R$. See also [Carrasco et al.](https://arxiv.org/abs/1701.05355) for a related symmetry question. I use [Qian's compression and determinant representation](https://github.com/QingyunQian/OpenProblemHunter/blob/e04af41689b8b5a290ff2fb8ff812f9084ea820d/problems/PC-091025/proof.md) ($N\le3k$), the integrated estimate of [Kuang](https://github.com/fykuang02/open-problem/blob/11d973c9649c08559271ccb1d6b40acf7d7a0541/problems/PC-91025/README.md) ($N=4$) and the singular-direction approach of [Ma](https://github.com/yuema137/physics-commons-tasks/blob/0a2216c61a0655818ec22d635ca05ecb25f37bef/results/pc-091025-six-block-entropy/six-block-entropy.md) ($N=R+1$, $N\le6k$). The ingredients here are paired scalar supporting slopes, the nilpotent trace cancellation and, for the first case, the projected-power determinant. All estimates are proved below, with a short exact arithmetic certificate for the numerical inequalities.

## 2. Matrix representation

Let $s=2\mathbf{1}_E-1$ with coefficients taken against $e^{-ij\theta}$ using probability measure. Put $F(z)=2\sum_{j\ge1}\hat s_j z^j$. Then $|\Re F|<1$ by Poisson extension. For the oriented arcs $(a_j,b_j)$ expansion of the logarithms gives
$$
 e^{i\pi F/2}=\prod_j\frac{1-ze^{-ib_j}}{1-ze^{-ia_j}}.
$$
Thus $B=\tan(\pi F/4)$ maps the disk to itself, has boundary modulus one almost everywhere and is rational of degree at most $R$. It has zero order $k$ at zero. In particular it is a finite Blaschke product, as follows by dividing out its zeros and applying the maximum principle in both directions. Conversely for the examples above $\Re(4\arctan B/\pi)$ has boundary values $\operatorname{sign}(\Re B)$ and vanishing mean.

For the lower shift $J$ of size $N$ put $T=B(J)$, $A=\arctan T$ and $H=A+A^*=\pi(C_N(E)-I/2)$, using the question's Fourier convention. Evaluation on the strictly lower triangular matrices uses finite series. The compression $T$ of multiplication by $B$ is contractive. If $B=P/Q$ in reduced form, multiplication preserves norms without truncation on $Qh$ for $\deg h<N-R$. Thus for $p=N-R$ we can take orthonormal frames $L,M$ of $p$ columns such that
$$
 TL=M,\quad T^*M=L,\quad U=ML^*,\quad V=T-U,\quad
 VL=0,\quad M^*V=0,\quad x=\|V\|_F^2=\|T\|_F^2-p.
$$
If $x=0$, rank $T=p=N-k$ by the zero order, so $k=R$ and $B$ is a phased $z^R$. This is a rotation of the benchmark. For that benchmark $T^2=0$ whenever $N\le2R$, as throughout the two cases.

Write $b=2/\pi$ and $\langle\cdot\rangle$ for the uniform average on $0<t<b$. For $\sigma=\pm1$ set
$$
 Y_\sigma=A(I-\sigma t A)^{-1},\qquad
 \Phi_t(Y)=-t^{-2}\log\det(I-t^2Y^*Y).
$$
Congruence of $I-\sigma tH$ by $(I-\sigma tA)^{-1}$ gives $I-t^2Y_\sigma^*Y_\sigma>0$ with the same determinant. Indeed $0<C_N<I$ by testing nonzero polynomials on both sets of positive measure. Expansion of the scalar binary entropy, or integration of the logarithm series, gives
$$
 D=\frac{\pi^2}{4}(N\log2-S_N(E))
   =\left\langle\frac{\Phi_t(Y_+)+\Phi_t(Y_-)}2\right\rangle .
$$
The target is $D\ge pD_0$ for $D_0=\langle-t^{-2}\log(1-t^2)\rangle$. In particular $D\ge\operatorname{tr}(H^2)/2=\|A\|_F^2$, by keeping the first term of the series and using triangularity.

## 3. Two supporting slopes

Use a common change of basis in $L,M$ to diagonalize $K=(C+C^*)/2$ where $C=L^*M$. Write $r_i=K_{ii}$, $u_i=M e_i$, $v_i=L e_i$. Put $g_t(y)=-t^{-2}\log(1-t^2 y^2)$ for real $|y|<1/t$. If $y_i=\Re(u_i^*Yv_i)$, then
$$
 \Phi_t(Y)\ge \sum_i g_t(y_i)+2\Re\operatorname{tr}(V^*Y)-x. \tag{1}
$$
Indeed the squared Frobenius term orthogonal to the real span of $u_i v_i^*$ is bounded below by its affine support at $V$. For powers $m\ge2$, $\operatorname{tr}(Y^*Y)^m\ge\sum_i |y_i|^{2m}$ by scalar Jensen in each unit vector and completion of the frame.

Let $q=2/(1-t^2)=g_t'(1)$ and $\psi$ be the convex conjugate of $g_t$. Then $\psi'(q)=1$ and
$$
 \psi''(s)=f(ts),\qquad f(w)=\frac1{\sqrt{1+w^2}(1+\sqrt{1+w^2})}.
$$
Use the affine support of slope $q(1+\sigma t r_i)$ for the $i$th term of (1). Write
$$
 Y_\sigma=\sum_{n\ge1}\sigma^{n-1}a_n(t)T^n,\qquad
 \sum a_n(t)z^n=\arctan(z)/(1-t\arctan z).
$$
Here $a_1=1$, $a_2=t$, $a_3=t^2-1/3$. The first two powers project to $1+\sigma t r_i$. Relative to $g_t(1)$ their averaged lower bound from the two supports is at least $r_i^2$ times
$$
 G(t)=qt^2-\frac{(qt)^2}{16}
 [4 f(tq)+3 f(tq(1-t/2))+f(tq(1-t))].
$$
In fact the cost in the dual is the symmetric second difference divided by two, with displacement $qt|r_i|$. Taylor's integral remainder uses weight $1-u$ on $[0,1]$. For the positive displacement use $f(tq)$ throughout, for the negative displacement use the two half intervals of weights $3/8$ and $1/8$. This uses $|r_i|\le1$. The certificate gives $\langle G\rangle>0.22$.

For odd $n\ge3$ set $A_n=\langle qa_n\rangle$, $B_n=\langle2a_n\rangle$. For even $n\ge4$ set $A_n=\langle qt a_n\rangle$. Put $Z_n=M^*T^n L$. Averaging (1) now yields
$$
\begin{aligned}
 D-pD_0\ \ge\ &x+0.22\|K\|_F^2\\
 &+\sum_{n\ge3\ {\rm odd}}\Re\left(A_n\operatorname{tr} Z_n+B_n\operatorname{tr}(V^*VT^{n-1})\right)\\
 &+\sum_{n\ge4\ {\rm even}} A_n\Re\operatorname{tr}(K Z_n).
\end{aligned} \tag{2}
$$
Here $V^*T=V^*V$. The crucial cubic identity follows from $Z_3=L^*TM$ and $\operatorname{tr}T^2=0$:
$$
 \operatorname{tr} Z_3=\tfrac12(\operatorname{tr} C^2-\operatorname{tr} V^2).
$$
Since $\Re\operatorname{tr} C^2\le\|K\|_F^2$, $|\operatorname{tr} V^2|\le x$, $-0.426<A_3<0$, the scalar cubic and the positive curvature term together cost at most $0.213x$. If $T^4=0$, only the residual cubic remains, of absolute value at most $0.397x$ by contraction. This proves case 2 with strictness for $x>0$.
## 4. A determinant for one unit direction

Let $p=1$. We need only consider $D\le D_0$ and $x>0$. For every strictly lower triangular $W$,
$$
 \|W^j\|_F^2\le \|W\|_F^{2j}/j!.
$$
Indeed the squared norm of row $i$ of $W^j$ is at most the squared norm of row $i$ of $W$ times the sum of the squared row norms of $W^{j-1}$ at smaller indices. Iteration gives the elementary symmetric sum in the squared row norms. With $W=A$ and $D_0<1.09$, the power series of $\tan A$ gives $\|T\|_F^2<1.5$. For this check the coefficients through degree nine are used exactly, and the remaining coefficients are at most one by induction from $(\tan z)'=1+\tan^2 z$. Successive odd tail bounds starting at degree eleven have ratio at most $1.09/12$.

Set $\tau=x^{1/4}<0.85$, $c=L^*M$ and $\ell=|c|/\tau$. As $V$ kills $L$ and has range perpendicular to $M$,
$$
 |c|^2\le 2|L^*VM|+x\le2\sqrt{x}(1-|c|^2)+x,\qquad
 \ell^2\le (2+\tau^2)/(1+2\tau^2).
$$
The first inequality uses $\operatorname{tr}T^2=0$. By the rank-one determinant identity and nilpotency,
$$
 \det(I-zV)=1+zL^*(I-zT)^{-1}M
 =1+\sum_{j\ge1} Z_{j+1} z^j.
$$
For $m\ge2$, $|\operatorname{tr}V^m|\le x^{m/2}$. The logarithmic derivative of the determinant therefore gives
$$
 |Z_{j+1}|\le\tau^j P_j,\quad P_0=1,\quad P_1=\ell,\qquad
 P_j=\frac{\ell P_{j-1}+\sum_{m=2}^j\tau^m P_{j-m}}{j}.
$$
Writing $M_j(S)=\sqrt{S^j/j!}$, $S=1+\tau^4$, we also have $|Z_n|\le M_n(S)$. Finally
$$
 |\operatorname{tr}(V^*VT^{n-1})|\le x M_{n-1}(S)/\sqrt{2}.
$$
Indeed the numerical radius of a strictly lower triangular matrix is at most its Frobenius norm divided by $\sqrt{2}$ by Cauchy–Schwarz and $\sum_{i>j}|w_i w_j|^2\le1/2$ on unit vectors. Apply this to a spectral decomposition of $V^*V$.

## 5. Reproducible rational inequalities

[check.py](check.py) verifies the following bounds using integers and fractions. All upward square roots are computed by integer square root plus one unit at the indicated decimal scale. The enclosure of $b$ uses Machin's identity with alternating arctangent sums. The integral of $G$ is bounded below on 640 equal cells using lower endpoints for positive increasing factors, upper endpoints for subtracted factors, and the decreasing property of $f$ with a lower bound for its argument. For the coefficients through degree 19 expand $q/2=\sum_{j\ge0}t^{2j}$ through $j=47$ with geometric remainder. Average each monomial $t^i$ as $b^i/(i+1)$, a function of $b$ with derivative at most one.

After using the cubic estimate in (2), divide the possible losses by $x$. On each interval $l\le\tau\le h$ of width $0.01$ from zero to $0.85$ use $r=\sqrt{(2+l^2)/(1+2l^2)}$ and evaluate $P$ at $(\ell,\tau)=(r,h)$. Put $e_n=1$ for even $n$ and zero otherwise. The total upper bound is
$$
 \frac{|A_3|}2+
 \sum_{n=4}^{19}|A_n|r^{e_n}
 \min\left(h^{n-5+e_n}P_{n-1},\,
 \frac{h^{e_n}M_n(1+h^4)}{l^4}\right)
 +\sum_{n=3,5,\ldots,19}|B_n|M_{n-1}(1+h^4)/\sqrt{2}
 +0.01 .
$$
Omit the second entry of the minimum at $l=0$. All remaining exponents are nonnegative. The largest certified bound is $0.8749047$. In particular the strict margin holds even as $x$ decreases to zero.

For the last $0.01$, Cauchy's estimate on radius $4/5$ gives $|a_n|\le4(5/4)^n$ since $|\arctan z|\le\log3<1.1$ there and $b<0.64$. Also $q<4$. The generating series of $P_j$ is bounded coefficientwise by $\exp(\ell z)/(1-z)$ since $\tau\le1$, so $P_j<5$. Split at $\tau=7/20=d$. At degrees $n\ge20$, an upper bound per degree, adding the bounds for both ranges, is
$$
 4(5/4)^n\left[4\big(5d^{n-5}+M_n(3/2)/d^4\big)+2M_{n-1}(3/2)\right].
$$
This uses $|r_1|\le1$ for the actual scalar diagonal entry. Each term decreases by a factor at most $1/2$, and twice the first bound is below $0.01$. Consequently $D>D_0$ if $x>0$ under the contrary assumption $D\le D_0$. This proves case 1 and its equality statement.

The comparison for all remaining block lengths and unrestricted seas is open here. In particular when $N>2R$, counting unit directions alone misses a strictly positive extra entropy cost of the benchmark's longer chains.
