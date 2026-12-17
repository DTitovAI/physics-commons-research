# An effective finite-dimensional characterization of the KCBS measurement-order constant

Denis Titov · Independent researcher · [PC-90247](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90247)

## 1. Result

Use chord order $A_i=P_{2i}$, with indices modulo five. Thus $A_i A_{i+2}=0$. Write
$$
 S=\sum_i A_i,\quad V=\lambda_{\max}(S)-2,\quad
 t_i=\|[A_i,A_{i+1}]\|,\quad M=\max_i t_i t_{i+2}.
$$
Let $C(d)$ be the least nonnegative coefficient in $V\le C(d) M$ for all complex pentagons on $\mathbb C^d$, allowing zero projections. Padding by zeros includes smaller dimensions. Put
$$
 \eta=10^{-6},\qquad b=1+\eta,\qquad D_L=5+20\cdot 4^L,\qquad \rho=b^{-L}.
$$

**Theorem.** For every integer $L$ with $\rho\le1/2$ the unrestricted sharp coefficient satisfies
$$
 \boxed{ C(D_L)\ \le\ C_*\ \le\ (1+\rho^2)\, C(D_L). }\tag{1}
$$
This determines the constant to any prescribed certified absolute gap by finite real algebraic decisions. The dimension bound is polynomial in the inverse gap with a very large exponent. A separate estimate requiring no large calculation is
$$
 C_*\le 5(\sqrt5-1)/2<3.091 .\tag{2}
$$

The key is a finite compression preserving the top Rayleigh quotient from below and increasing each commutator norm by a small **relative** factor. An additive error would be inadequate for arbitrarily small $M$. We allow all ranks, unequal overlaps and complex phases. There is no assumption that an extremizing sequence has any symmetry.

## 2. Preliminary estimates

For an orthogonal projection $A$ write another projection $B$ in range/kernel blocks with upper row $(E,F)$. Then $FF^*=E-E^2$ and the commutator has off-diagonal blocks $F,-F^*$. If $U_i$ are isometries onto the five ranges, put $X_i=U_i^*U_{i+1}$, from space $K_{i+1}$ to $K_i$. It follows that
$$
 t_i^2=\max_{s\in\operatorname{sv}(X_i)}s^2(1-s^2)\le1/4
\tag{3}
$$
with empty maximum taken as zero. The block Gram matrix $G$ has identity diagonal, $X_i$ along the forward edges and zero elsewhere except for adjoints. Conversely such a positive semidefinite matrix gives the projections by factoring it as $U^*U$. The top eigenvalue of $S=UU^*$ is the top Gram eigenvalue when the sum is nonzero. See [Ma, Lemma 1](https://github.com/giugame/kcbs-pentagon-commutator-bound/blob/d1f1ec09959988cb5891472cf7ea39c4bbcc7708/paper/main.pdf) and [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2448).

One always has $\lambda_{\max}(S)\le\sqrt5$. Conjugate $G$ by fifth-root phases on the five blocks using forward phase $e^{\pm4\pi i/5}$ and take the mean. This gives $I+\cos(4\pi/5)(G-I)\succeq0$, proving the assertion. Equality holds for the scalar Gram with all edges $(\sqrt5-1)/2$, by its five Fourier eigenvalues. Its excess and $M$ both equal $\sqrt5-2$. Consequently $C(d)\ge1$ for $d\ge5$. If $M\ge6/25$, then $V\le\sqrt5-2<6/25\le M$. Restrict the compression to $M\le6/25$.

### A five-vector estimate

Set $C_i=[A_i,A_{i+1}]$ and $B=\sum C_i$. There is an operator identity
$$
 S(S-I)^2(S-2I)=
 2\sum_i(C_i^* C_{i+1}+C_{i+1}^* C_i)-B^*B .\tag{4}
$$
For details put $E=S^2-S=\sum_i(A_iA_{i+1}+A_{i+1}A_i)$. The left side is $E^2-2(S-I)E$. On the right use coefficients $-1,+1,-1$ on ordered products $C_i^*C_j$ at cyclic distances $0,1,2$. After deleting adjacent repetitions and words containing a forbidden pair, the coefficients on **each** surviving word in both expansions are as follows. List a starting site and steps along chord order, with either first sign and all rotations.

| Steps of reduced word, up to reversing every sign | coefficient |
|---|---:|
| empty step list, or $+$ | 0 |
| $+-$ or $++$ | $-1$ |
| $+++$, $++-$, $+--$ or $+-+$ | 1 |

For five vectors $c_i$ in a complex Hilbert space let
$$
 \mathcal F=4\operatorname{Re}\sum_i\langle c_i,c_{i+1}\rangle-\|\sum_i c_i\|^2,\qquad
 m=\max_i\|c_i\|\|c_{i+2}\|.
$$
We claim $\mathcal F\le5(\sqrt5-1)m$. If $m=0$ the nonzero vectors lie on at most one edge and the expression is nonpositive. Otherwise rescale so $m=1$. Let $c_0$ have greatest norm $t\ge1$, set $h=t^{-2}$, and put $u=c_1+c_4$, $v=c_1-c_4$, $w=c_2-c_3$, $z=c_2+c_3$. Direct expansion gives
$$
 \mathcal F=-\|c_0-u\|^2-\|w\|^2+2\operatorname{Re}\langle v,w\rangle-2\operatorname{Re}\langle c_0,z\rangle .
$$
The two neighbors have product of norms at most one and each norm is at most $t$. Their squared norms therefore sum to at most $t^2+t^{-2}$, by maximizing $a^2+a^{-2}$ on $[1,t]$ or taking both at most one. Also $\|w\|^2+\|z\|^2\le4h$. With $p=\|u\|/t$, $q=t\|w\|$, it follows that
$$
 \mathcal F\le -(1-p)^2/h-h q^2+2q\sqrt{2+2h^2-p^2}+2\sqrt{4-q^2}.
$$
Let $x=(\sqrt5-1)/2$. Bound the mixed term by $(2+2h^2-p^2)/(h+x)+(h+x)q^2$. Completing the square first in $p$ and then in $\sqrt{4-q^2}$ gives
$$
 \mathcal F\le\frac{2+2h^2}{h+x}-\frac1{2h+x}+4x+\frac1x\le10x .
$$
Indeed $10x$ minus the middle expression, multiplied by $(h+x)(2h+x)$, is $(1-h)(4h^2+(6-8x)h+10x-6)\ge0$.

Apply this to $c_i=C_i\psi$ for a unit top eigenvector of $S$. The right side of (4) in this vector is $\mathcal F$ and $m\le M$. If $\lambda=\lambda_{\max}(S)>2$, this gives
$$
 \lambda(\lambda-1)^2(\lambda-2)\le5(\sqrt5-1)M,
$$
proving (2), including the zero-score case. The vector inequality is sharp for five unit vectors at successive angles $2\pi/5$. Such sharpness alone says nothing about attainability by the commutator vectors.

## 3. Separating large and small singular values

Take $M\le6/25$ and $V>0$. On edges with $t_i<1/2$ set
$$
 a_i=\sqrt{(1+\sqrt{1-4t_i^2})/2},\qquad
 \tau_i^2=(1-a_i^2)/a_i^2=t_i^2/a_i^4\le4t_i^2 .
$$
The singular values of $X_i$ are at most $\sqrt{1-a_i^2}$ or at least $a_i$. From a common coordinate space $H_i$ for the latter ones take left and right singular isometries $L_i:H_i\to K_i$ and $R_i:H_i\to K_{i+1}$. Thus
$$
 X_i R_i=L_i B_i,\qquad X_i^*L_i=R_i B_i,\qquad a_i I\le B_i\le I .
$$
Spaces of dimension zero are allowed. For $t_i=1/2$ use $H_i=0$, $a_i=1/\sqrt2$, $\tau_i=1$. No spectral control of that edge will be needed, since its score already has the universal upper bound.

Define $C^{(i)}=L_{i+1}^*R_i:H_i\to H_{i+1}$ and $\kappa_i=\|C^{(i)}\|$. Then
$$
 \kappa_i\le \tau_i\tau_{i+1}.\tag{5}
$$
In fact $U_iL_i$ and $U_{i+2}R_{i+1}$ have orthogonal ranges. Project both onto $\operatorname{ran} U_{i+1}$ and its complement. Their projected cross Gram on the first part is $B_i R_i^*L_{i+1} B_{i+1}$. Its negative is the cross Gram on the complement, whose norm is at most $\sqrt{1-a_i^2}\sqrt{1-a_{i+1}^2}$. This proves (5). All $\kappa_i<1$ by the convention at half.

At site $i$ use coordinates $(l,r,f)\in H_{i-1}\oplus H_i\oplus Z_i$, with $Z_i$ the orthogonal complement of the two incident high spaces inside $K_i$. The map
$$
 T_i(l,r,f)=(I-L_iL_i^*)R_{i-1}l+L_i r+f
\tag{6}
$$
is invertible, since the three ranges are orthogonal and the first block has Gram $I-C^{(i-1)*}C^{(i-1)}>0$. The first block is deliberately orthogonal to the outgoing high space. In particular $T_{i+1}(r,C^{(i)}r,0)=R_i r$. No uniform bound on the inverse of (6) is used.

Choose positive weights $w_i$, taking $w_0=1$. Require $w_{i+1}/w_i\le6/5$ when $t_{i+1}^2\le6/25$, and $\le4/5$ otherwise. There are at most two scores with square exceeding $6/25$, since any two such indices must be neighbors. Thus the product of allowed ratios is at least $(6/5)^3(4/5)^2>1$. Use equality for the first four steps. The closing ratio is allowed and $2/5\le w_i\le3$. As $\tau_{i+1}^2\le2/3$ on a small edge, we have
$$
 w_{i+1}\kappa_i^2\le (4/5) w_i\tau_i^2,\qquad
 2(1-a_i)w_i-a_i w_{i+1}\kappa_i^2\ge 0.007\,\tau_i^2 .\tag{7}
$$
For the second inequality use $2(1-a_i)=a_i\tau_i^2\cdot 2a_i/(1+a_i)$ and $a_i\ge1/\sqrt2$.

## 4. A finite Gram matrix retaining the witness

Take a top Gram vector $(y_i)$ and write $y_i=T_i(l_i,r_i,f_i)$. In $H_i$ start with $E_i^0=\operatorname{span}\{r_i,l_{i+1}\}$. Grow all five spaces simultaneously by
$$
 E_i^{j+1}=E_i^j+B_i E_i^j+C^{(i-1)} E_{i-1}^j+C^{(i)*} E_{i+1}^j.
$$
Call the successive orthogonal increments layers, starting with layer zero. The sum of dimensions at step $L$ is at most $10\cdot4^L$. Each of $B_i,C^{(i)}$ changes layer by at most one, since we included the adjoint action as well. On the complement of $E_i^L$ use one final layer $L+1$. Put $F_i$ equal to the projection onto $E_i^L$.

On layer $j$ set the diagonal operators $W_i,c_i,s_i$ respectively to
$$
 z_j=\min(1,b^{j-L}),\qquad
 \cos\theta_j,\quad\sin\theta_j,\qquad
 \theta_j=\frac{\pi}{2}\frac{z_j-\rho}{1-\rho}.
$$
Thus $c_i$ acts by one on the starting space, by zero from layer $L$ on. Here the symbols $c_i$ are operators, unrelated to Section 2. In particular
$$
 0\le s_i\le4W_i,\qquad W_i\le s_i+\rho I .
\tag{8}
$$

For a site vector $u=(l,r,f)\in E_{i-1}^L\oplus E_i^L\oplus\operatorname{span}\{f_i\}$ define a new synthesis map
$$
 J_i u =
 U_i T_i(c_{i-1}l,c_i r,f)
 \ \oplus\ \sqrt{w_{i-1}}\,s_{i-1}l\ \oplus\ \sqrt{w_i}\,s_i r .
\tag{9}
$$
In this notation the first component uses the original common ambient space and the other components go into mutually orthogonal spaces indexed by the **edges**. The incoming slot at $i+1$ and outgoing slot at $i$ use the same copy of $E_i^L$. All other edge slots are zero. Each $J_i$ is injective by (6) and $c_i^2+s_i^2=I$. Ranges two apart are orthogonal. Let the new projections be the projections onto these five ranges, taking their joint span as ambient space. Its dimension is at most $5+20\cdot4^L$.

Normalize the local domains by the norms $\|J_i u\|$. The original maximizing inputs are included, unchanged, since (9) maps $(l_i,r_i,f_i)$ exactly to $U_i y_i$ with no edge part. Thus the Rayleigh quotient of the new synthesis Gram is at least the original one at that input, and the new excess is at least $V$. It remains to check the singular values after this change of metric.

## 5. Relative score control

Fix $i$ with $t_i<1/2$. Suppress $i$ and denote next-edge quantities by primes, writing $C=C^{(i)}$ and $\kappa=\kappa_i$. Let $m=\dim E_i^L$. On the left-site subspace $r=0$ of codimension $m$, the original part in (9) is orthogonal in local coordinates to $L_i H_i$. There is no shared auxiliary edge component. By (3) and the original low singular bound, its inner product in absolute value with any right-site output is at most $\sqrt{1-a^2}$ times the product of the two new norms. Thus at most $m$ singular values can exceed $\sqrt{1-a^2}$.

For the top $m$ singular values use the left input $(0,r,0)$ and the right input $(r,C_f r,0)$, where $r\in E_i^L$ and $C_f=F' C F$. These are vectors on consecutive sites. The defect in (6) is
$$
 D r=(c' C_f-Cc)r=(c'C-Cc)r .
$$
The last expression holds on the retained space, since $c'$ vanishes outside it. In particular the right original component before applying $U_{i+1}$ is $R_i c r+L_{i+1} D r$.

### Layer estimates

A map of norm $K$ with layer bandwidth one is a sum of three block diagonals, each of norm at most $K$. Indeed each single diagonal acts between orthogonal sums by its individual blocks. The ratio of weights on neighboring layers is at most $b$ in either direction. Thus
$$
 \|W' C W^{-1}\|\le4\kappa,\qquad
 \|W B_i W^{-1}\|\le4 .
$$
For two indices $j,k$ differing by at most one, $|z_k-z_j|\le\eta\min(z_k,z_j)$. The angle has slope at most $\pi$ in $z$. Thus the sine difference is bounded by $4\eta z_j$, and the cosine difference by $16\eta z_k z_j$ using the sine bound in (8). The equal-layer differences vanish. Applying these bounds separately on the two off-diagonals gives
$$
 \|(W')^{-1}(c'C-Cc) W^{-1}\|\le32\eta\kappa,\quad
 \|(s'C-Cs)W^{-1}\|\le8\eta\kappa .\tag{10}
$$
For $R=\|W r\|$ and $q=\|s r\|$, consequences are
$$
 \|(W')^{-1}D r\|\le32\eta\kappa R,\quad
 \|s'C_f r\|\le\kappa(q+8\eta R),\quad
 \|W'C c r\|\le4\kappa R,\quad
 \|W'C B_i c r\|\le16\kappa R .
$$
The second estimate uses compression by $F'$ on the output.

### Comparison in the new metric

Write $d=\|c r\|^2+w_i q^2$ for the squared left norm. The squared right norm $e$ and real inner product $n$ are
$$
\begin{aligned}
 e&=d+2\operatorname{Re}\langle C c r,D r\rangle+\|D r\|^2
               +w_{i+1}\|s'C_f r\|^2,\\
 n&=\langle c r,B_i c r\rangle+w_i q^2+
                    \operatorname{Re}\langle C B_i c r,D r\rangle .
\end{aligned}
$$
These follow directly from (9) and $X_i^*L_i=R_i B_i$. Pair each defect with the preceding vector using $W'$ and its inverse. Since $q\le4R$ and $w_{i+1}\le3$, the estimates give
$$
 e\le d+w_{i+1}\kappa^2 q^2+500\eta\kappa^2 R^2,\qquad
 n\ge a d+(1-a)w_i q^2-512\eta\kappa^2 R^2 .
$$
For example the coefficient for the first error is at most $256+1024\eta+3(64+64\eta)<500$. Therefore
$$
 2n-a(d+e)\ge 0.007\,\tau_i^2 q^2-2000\eta\kappa^2 R^2
              \ge -0.004\,\tau_i^2\rho^2\|r\|^2 .
$$
Here we used (7), $\kappa^2\le\tau_i^2$ and $R^2\le2q^2+2\rho^2\|r\|^2$. As $d\ge (2/5)\|r\|^2$, this implies
$$
 n\ge (a-0.01\,\tau_i^2\rho^2)(d+e)/2
   \ge (a-0.01\,\tau_i^2\rho^2)\sqrt{de}.
$$
Every vector in the $m$-dimensional left trial space thus has a partner witnessing normalized overlap at least $a-0.01\tau_i^2\rho^2$. Min-max gives this lower bound for the first $m$ singular values, including the case of unequal ranks since the right trial embedding is injective. When $m=0$ only the low estimate is needed.

The function $s^2(1-s^2)$ increases up to $1/\sqrt2$ and has absolute derivative at most two on $[0,1]$. For the high singular values lying below $a$ use the derivative bound, for those above use monotonicity. Together with the low estimate this shows
$$
 \widetilde t_i^2\le t_i^2+0.02\,\tau_i^2\rho^2
       \le (1+\rho^2)t_i^2.
$$
The convention for $t_i=1/2$ gives the same result automatically. The estimate also retains zero scores exactly. Consequently $\widetilde M\le(1+\rho^2)M$ and
$V\le\widetilde V\le C(D_L)\widetilde M$. This proves (1) in the remaining regime.

## 6. How the characterization gives certified bounds

Given a positive rational gap $g$, take the first integer $L$ for which $b^{-2L}\le\min(1/4,g/8)$. This is a rational test. For $d=D_L$, bisect $[0,4]$ on the following monotone predicate at rational $r$.

**Predicate.** For every five Hermitian idempotents of size $d$ with the required orthogonalities, and real numbers $t_i\ge0$ satisfying the following conditions, $(2+r M)I-S$ is positive semidefinite. The conditions on each $t_i$ are that $t_i^2 I-C_i^*C_i$ is positive semidefinite and singular, with $C_i$ as in (4). The maximum defining $M$ uses five products and may be encoded by five weak inequalities together with equality for at least one of them.

This is a first-order sentence over the reals by splitting real and imaginary parts and testing all principal minors. Real closed field quantifier elimination decides it exactly, with no oracle for infinite-dimensional operators. For background see [Basu, Algorithms in Real Algebraic Geometry, Section 2](https://www.math.purdue.edu/~sbasu/raag_survey2011_final-sep4-2014.pdf). Positive excess occurs, and feasibility is closed in the coefficient. Stop at bracket $[l,u]$ of width at most $g/2$ and output
$$
 [l,\ \min\{4,(1+\rho^2)u\}].
$$
The gap is at most $g/2+4\rho^2\le g$. At any rejected rational coefficient the negated sentence supplies a finite witness by real algebraic sampling. The brackets can also be used without extracting witnesses. This proves sharpness of the characterization even if no fixed rank attains the optimum.

Only the matrix dimension is bounded polynomially in $1/g$ for small $g$, by the displayed choice of $L$. No practical running time is claimed. The elementary estimate (2) is immediately usable. We have not identified a closed form or computed the constant to high precision.
