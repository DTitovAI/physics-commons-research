# A uniform logarithmic asymptotic for the square real Gaussian cascade

Denis Titov · Independent researcher · PC-90333

## Claim and inputs

Use $N=2n$ independent real $n$ by $n$ matrices with independent standard normal entries. Let $p$ be the probability that the **squared operator norm** of their product is at most $e^{-L}$. Take the normalization in [Zhang and Cui, §§1–3, 6](https://github.com/DelicateNorman/real-gaussian-outage/tree/97bdda4f76a4ac63046a798ab80714518db072ce), abbreviated ZC. Explicitly, put
$$
 a=(n+1)/4,\quad\alpha=na,\quad h=1+n/2,\quad
 S(b)=\prod_{j=1}^b\Gamma(j/2),\qquad
 B_r=\prod_{j=0}^{r-1}\frac{j!}{(N-r+j)!},\quad d_r=r(r-1)/2,
$$
$$
 K=\frac{2^{-N\alpha}\pi^{2\alpha} B_n S(n+1)}
 {S(n)^{N+1}\sqrt\pi\,\Gamma(h)^n},\qquad
 T=L+N(\log 2-\gamma)+\psi(h)-\psi(1/2),\qquad t=n/T .
$$
Here $\gamma$ is Euler's constant and $\psi$ the digamma function.

**Theorem.** For absolute $C_0,c>0$, uniformly for $L\ge C_0 n$,
$$
 \log\frac{p}{K e^{-\alpha L}T^{n^2}}
 =-\frac{\pi^2}{3}(n^2-1)t^2+O(n^2t^3)+O(e^{-cL}). \tag{1}
$$
Consequently the answer to PC-90333 is yes. If $L/n\to\infty$ and $L/n^2\to0$, then $t\to0$, $n^2t^2\to\infty$, and the logarithm divided by $n^4/T^2$ tends to $-\pi^2/3$. The error in (1) need not tend to zero in this range. The statement concerns logarithmic accuracy.

**A sharper threshold.** Let $\zeta(3,x)=\sum_{l\ge0}(x+l)^{-3}$ and $\zeta(3)=\zeta(3,1)$. In (1) one can replace $O(n^2t^3)$ by
$$
 \frac{n^2-1}{3n}\left(2n\zeta(3)-\zeta(3,1/2)+\zeta(3,h)\right)t^3+O(n^2t^4). \tag{1a}
$$
In particular for $L/n\to\infty$ the ratio of $p$ to the **quadratically corrected** prediction
$K e^{-\alpha L}T^{n^2}\exp(-\pi^2 n^4/(3T^2))$
tends to one if and only if $L/n^{5/3}\to\infty$. When $L/n^{5/3}\to d\in(0,\infty)$ this ratio tends to $\exp(2\zeta(3)/(3d^3))$, and it tends to positive infinity when $L/n^{5/3}\to0$. Thus the logarithmic statement continues below a genuine transition for relative accuracy.

The input is the operator-ball contour of ZC, recalled in §1 and checked in the appendix. The new estimates use a uniform complex neighborhood for a finite moment determinant, a centering argument for quadratic functions of traces, and a comparison **relative to** the all-residue term when a few lines stay free. All constants below are absolute and may increase.

## 1. Scaling the residues

Set $X=2^N e^L$, $H(v)=-v\tan(\pi v)$, $U(v)=\tan(\pi v)/(\pi v)$ and
$$
 W(z)=\Gamma(1+z)^N
 \frac{\Gamma(1/2-z)\Gamma(h)}{\Gamma(1/2)\Gamma(h-z)}
 e^{(L+N\log2-T)z},\qquad
 F_r(z)=\prod_i W(z_i)\prod_{i<j}U(z_i-z_j).
$$
The coefficients of $z^j$ in the logs of $W,U$ are denoted by $w_j,u_j$. Both logs start at degree two. The second is even, $u_2=\pi^2/3$, and $|w_j|\le n C^j$, $|u_j|\le C^j$. These follow by the log-gamma series (for $j\ge2$ use $\sum_{l\ge0}(h+l)^{-j}$) and analyticity in a fixed disk. In particular $W$ is independent of $L$.

With $D_n=\pi^{n/2}/(n!S(n))$, ZC (2) gives
$$
 p=\frac{D_n S(n+1)X^{-\alpha}}{\sqrt\pi S(n)^N}
 \int_{\Re z_i=1/8}
 \prod_i\left(X^{z_i}\Gamma(z_i)^N\frac{\Gamma(1/2-z_i)}{\Gamma(h-z_i)}
 \frac{dz_i}{2\pi i}\right)
 \prod_{i<j}H(z_i-z_j). \tag{2}
$$
Move to $-1/4$ in each variable. The range of real differences avoids the poles of the tangent, and the only scalar pole crossed is zero. This can be done successively at fixed size by Stirling decay, keeping the small residue circles of radius below $1/16$. Dimension-uniform estimates for the resulting integrals come later.

Write $P_j=\sum_{i=1}^r y_i^j$ and $\Delta(y)=\prod_{i<j}(y_i-y_j)$. Define the signed complex functional, including $\mathcal E_0(1)=1$, by
$$
 \mathcal E_r f=
 \frac{(-1)^{d_r}}{r!B_r n^{r(N-r)}}
 \operatorname*{Res}_{y_i=0}
 \Delta(y)^2 e^{nP_1} f(y)\prod_i y_i^{-N}, \qquad 0\le r\le N. \tag{3}
$$
Residue means the coefficient of $\prod y_i^{-1}$. We show below that $\mathcal E_r1=1$. Under $z_i=t y_i$ the power prefactor is $t^{-r(N-r)}$, so the product with $n^{r(N-r)}$ gives $T^{r(N-r)}$. Since $H(v)=-\pi v^2U(v)$, the all-residue term divided by the denominator in (1) is exactly
$$
 A_n(t)=\mathcal E_n F_n(t y). \tag{4}
$$
All analytic substitutions within (3) may be made modulo each $y_i^N$.

## 2. A zero-free disk for one-body perturbations

For $g(y)=\sum_{j=1}^{N-1}g_jy^j$ let
$$
 Z_r(g)=\mathcal E_r e^{n g\cdot P},\qquad
 f_r(g)=n^{-2}\log Z_r(g),\qquad \|g\|=\sum_j R^j |g_j|.
$$
**Lemma.** There are fixed $R>1$ and $\eta>0$ such that all $Z_r$ are nonzero on $\|g\|<\eta$. The branches vanishing at zero satisfy
$$
 |f_r(g)-f_l(g)|\le C |r-l|/n,\qquad 0\le r,l\le N. \tag{5}
$$

### Finite Jacobi system

Use the symmetric bilinear form
$\langle p,q\rangle=\operatorname{Res}_{y=0} y^{-N} e^{ny+ng(y)}p(y)q(y)$
on the quotient by $y^N$. Write $D_r(g)$ for its leading moment determinant of size $r$ in increasing monomial order, with $D_0=1$ (these determinants are distinct from the constant in (2)). With $g=0$ and $n$ in the exponential replaced by $v$, the determinant is
$(-1)^{d_r} B_r v^{r(N-r)}$.
Indeed the entries are $v^{N-1-i-j}/(N-1-i-j)!$ with negative factorial indices giving zero. Extract powers, then multiply row $i$ by $(N-1-i)!$ to get the falling factorial Vandermonde at the decreasing nodes $N-1-i$. Expanding both Vandermondes in (3) proves the normalization and $Z_r(g)=D_r(g)/D_r(0)$.

Locally near zero the monic orthogonal basis $p_i$, $0\le i<N$, exists by these minors. Its squared norms are $h_i=D_{i+1}/D_i$. Multiplication by $y$ has matrix $J$ in the row convention $yp_i=p_{i+1}+a_i p_i+b_i p_{i-1}$, where $p_N=y^N=0$ in the quotient, $b_i=h_i/h_{i-1}$ for $1\le i<N$, and $b_0=b_N=0$. This follows by symmetry and degree. At zero,
$$
 a_i=(N-1-2i)/n,\qquad b_i=-i(N-i)/n^2 .
$$
For $a_i$ differentiate $\log h_i$ in $v$ at $v=n$, using monicity.

Fix complex $|c_j|\le1$, put $g_s(y)=\sum_{j=1}^{N-1} c_j s^j y^j$, and set $V=\sum j c_j s^{j-1} J^j$. While the minors are nonzero, differentiating orthogonality gives $\dot p=-nV_-p$ for the column of basis elements, with $V_-$ strictly lower triangular. Hence $\dot J=n[J,V_-]$ and
$$
 \dot h_i/h_i=nV_{ii},\quad
 \dot a_i=n(V_{i+1,i}-V_{i,i-1}),\quad
 \dot b_i=n b_i(V_{ii}-V_{i-1,i-1}). \tag{6}
$$
Missing subdiagonal entries are zero. The last identity also follows from the quotient of norms.

### Control through Taylor order n

A bound from a general Lipschitz estimate on (6) alone would lose a factor $n$. First extend the last two recurrences formally to rows $x=i/n$ of a doubly infinite matrix, with initial polynomials $2-1/n-2x$ and $-x(2-x)$, and use shifts by $1/n$. Formal coefficients are uniquely determined successively. The lower coefficient vanishes identically at $x=0,2$ by its equation. Any walk leaving the finite set of rows and coming back, as well as any walk for either missing subdiagonal entry, uses one of those zero lower coefficients. Thus the finite Taylor coefficients are exactly restrictions of the extended ones.

Write $a^{[k]},b^{[k]}$ for order $k$ in $s$. Their degrees in $x$ are at most $k+1,k+2$, respectively. Indeed in an entry of $J^j$ of column minus row displacement $d$, a walk of order $l$ has degree at most $l+j-d$ by allotting extra degrees $0,1,2$ to up, level and down steps. For order $k$ in $a$ use order $k-j$ at displacement $-1$ and the neighboring difference, lowering degree by one. For $b$ use displacement zero, the difference and the extra $b$ factor. This proves the induction.

Use $|p|_A=\sum_m |p_m|A^m$ for a polynomial, $A_k=5-2k/n$ for $0\le k\le n$, and let $U_k$ be the maximum of $|a^{[k]}|_{A_k},|b^{[k]}|_{A_k},\mathbf1_{k=0}$. For $d=1/n$ we have
$$
 |p(x+u)|_A\le |p|_{A+|u|},\qquad
 n|p(x\pm d)-p(x)|_A\le\frac{\deg p}{A+d}|p|_{A+d}
$$
by integrating the derivative. In the order $k-1$ right side of (6), an order $l$ factor from a walk of length $j$ has $l\le k-j$. Its available radius exceeds $A_k$ by at least $2j/n$, enough for all walk shifts and the additional neighboring difference. Apply the difference estimate to the whole walk product before multiplying by the outside $b$ if present. Its degree is at most $k+1$. Division by $k$ to obtain the coefficient absorbs this cost. Counting at most $3^j$ walks, with $U_*(z)=\sum_{l=0}^n U_l z^l$, gives
$$
 U_k\le C\sum_{j=1}^k j3^j [z^{k-j}]U_*(z)^{j+1}.
$$
The spare factor for the $a$ equation is harmless since $U_0\ge1$. The implicit series
$Y=M+C Y(3zY)/(1-3zY)^2$ for a fixed $M\ge U_0$
is analytic near zero by the implicit function theorem and majorizes these coefficients by induction. Thus $U_k\le C_1^{k+1}$ through order $n$.

### From the truncation to an actual solution

Let $Q(s)$ be the finite vector of Taylor polynomials through order $n$. On a sufficiently small fixed closed disk $|s|\le s_0$ both $Q$ and $Q'$ are bounded in entry maximum norm, by the preceding bound since $A_k\ge3$. Choose a fixed box containing these $Q$ with margin two. In it the right side $\Phi$ for $a,b$ has norm and Lipschitz constant at most $C_2 n$ after decreasing $s_0$. Indeed $J$ has bounded absolute row sum $B$, and differences of powers cost at most $jB^{j-1}$ times the row-sum difference. Take $s_0 B<1/2$.

The residual $Q'-\Phi(s,Q)$ vanishes to order at least $n$, so its norm is at most $C_3 n(|s|/s_0)^n$ by the maximum principle. Along any radial segment up to $\sigma<s_0$, before a first box exit or determinant zero, Gronwall bounds the error by
$C_3 n\sigma(\sigma/s_0)^n e^{C_2 n\sigma}$.
Choose a fixed $\sigma>0$ making this less than one for every $n$. No exit is possible. Nor can a determinant vanish, since up to the putative first zero its logarithmic derivative is $n\sum_{i<r} V_{ii}$, bounded for fixed $n$. This argument applies on every ray.

Take $R>1/\sigma$ and $\eta\le1/2$. Each $g$ in the ball is $g_\sigma$ for $c_j=g_j/\sigma^j$. There is a holomorphic log on the convex ball, and its value along this path is obtained by integrating (6). In the difference of two log determinants only $|r-l|$ bounded diagonal entries of $V$ remain. Division by $n^2$ proves (5).

## 3. Quadratic interactions and changes of the number of rows

We need (4) and its analogues with $r=n-k$ residues and free parameters $\lambda_l=-1/4+i v_l$, $v_l\in\mathbb R$, $1\le l\le k$. Factor out $\prod_l H(-\lambda_l)^r$ from the cross interactions. The remaining expectation is
$$
 M_r(t)=\mathcal E_r\exp\{n g^0\cdot P+P^\top B P\},
$$
where $B$ now denotes a matrix, with both indices from 1 to $N-1$,
$$
 B_{ij}=\tfrac12(-1)^j {i+j\choose j}u_{i+j}t^{i+j},
\quad
 g^0(y)=\sum_{j=1}^{N-1}\frac{w_j+r u_j}{n}t^j y^j
 +\frac1n\sum_{l=1}^k \log\frac{H(ty-\lambda_l)}{H(-\lambda_l)}
 \pmod {y^N}. \tag{7}
$$
In particular $M_n=A_n$. Expand $\frac12\sum_{a,b}\log U(t(y_a-y_b))$ to see (7), with the two endpoint powers using $P_0=r$. All diagonal pairs give zero. The matrix is symmetric since only even degrees occur. The cross logs vanish at zero and their coefficients before scaling by $t$ are bounded by $C^j$, uniformly in $v_l$, by bounding $H'/H$ in a fixed strip about real part $1/4$.

Use the complex bilinear pairing, with dual norm $\|m\|_*=\max_j |m_j| R^{-j}$. For sufficiently small fixed $|t|$,
$$
 \|g^0_n\|\le C|t|^2,\quad
 \|g^0_r-g^0_n\|\le C k|t|/n,\qquad
 \|B\|_{*\to\|\cdot\|}\le \sum_{ij} R^{i+j}|B_{ij}|\le C|t|^2 .
$$
Indeed $|B_{ij}|\le(C|t|)^{i+j}$. By Cauchy estimates in one or two unit directions on $\|g\|\le\eta/2$, (5) bounds $f_r$, the dual norm of its gradient and the operator norm of its Hessian by constants. The same bounds for their differences with row count $n$ are $O(k/n)$.

Choose $m=m_r$ and $g=g_r$ by
$$
 m=D f_r(g),\qquad g=g^0_r+2Bm .
$$
On a fixed closed dual ball of twice the gradient bound plus one, substitution on the right maps into that ball and contracts with constant at most $1/2$ for small $|t|$, with $\|g\|<\eta/4$. Iteration proves holomorphic dependence on $t$. Comparing two such equations gives
$\|m_r-m_n\|_*+\|g_r-g_n\|\le C k/n$.
Consequently, with $S_r=f_r(g)-m^\top Bm$,
$$
 |S_r|\le C,\qquad |S_r-S_n|\le C k/n. \tag{8}
$$
Completing the quadratic around $nm$ gives the exact formula
$$
 M_r=e^{n^2 S_r}D,\qquad
 D=\frac{\mathcal E_r e^{ng\cdot P+(P-nm)^\top B(P-nm)}}{Z_r(g)} .
$$

**Centered factor.** We prove $|D-1|\le C|t|^2$ uniformly. Introduce independent standard real Gaussians $Z_{ij}^\pm$ for each ordered pair, and form
$$
 \xi=\sum_{ij}\sqrt{B_{ij}/2}\big[(e_i+e_j) Z_{ij}^+
 +\mathrm i(e_i-e_j)Z_{ij}^-\big].
$$
Either square root works. The real Gaussian transform, extended to complex arguments, gives $\mathbb E e^{\xi\cdot x}=e^{x^\top Bx}$. Write $\rho=\|\xi\|$. It is bounded by a sum of absolute Gaussians with nonnegative weights totaling at most
$C\sum_{ij}(R^i+R^j)(C|t|)^{(i+j)/2}\le C' |t|$.
By convexity of the exponential of a square applied with normalized weights,
$\mathbb E e^{c\rho^2/|t|^2}\le C$ for $t\ne0$. Since residue extraction is finite in the quotient, Gaussian integration gives
$$
 D=\mathbb E\left[e^{-n\xi\cdot m}\frac{Z_r(g+\xi/n)}{Z_r(g)}\right]. \tag{9}
$$
For $\rho\le\eta n/4$, the linear term of $n^2 f_r(g+\xi/n)$ cancels exactly. Taylor's formula with the Hessian bound puts the integrand within $C\rho^2 e^{C\rho^2}$ of one. Its expected error here is $O(|t|^2)$.

On the complementary tail no logarithm at the displaced point is needed. Use (3) on unit circles, $|\Delta|^2\le 2^{2d_r}$, and
$B_r n^{r(N-r)}\ge 2^{-r(N-r)}$ by the individual factorial factors. With (5) for the denominator this bounds the integrand by $\exp(Cn^2+Cn\rho)$. On the tail the exponent is at most $C'\rho^2$, so the exponential moment gives an integrated error at most $C\exp(-c'n^2/|t|^2)$ after shrinking the fixed disk. This proves the centered bound, also immediate at zero. The factor $D$ itself is holomorphic by its original definition, independently of the Gaussian representation.

We obtain a holomorphic logarithm of $A_n$ vanishing at zero and bounded by $Cn^2$ on a fixed disk. Also, for $1\le k\le n$, (8) and the centered bound give
$$
 \left|\mathcal E_r\left(F_r(ty)\prod_{i,l}H(ty_i-\lambda_l)\right)\right|
 \le |A_n(t)|\, e^{Cnk}\prod_{l=1}^k[C(1+|v_l|)]^r . \tag{10}
$$
Here $|H(-\lambda_l)|\le C(1+|v_l|)$. In particular there is no fixed $e^{Cn^2}$ loss when only one line remains free.

## 4. Leading coefficient and the free lines

There is no linear term in (4). Its second coefficient, also that of its logarithm, is
$$
 (w_2+n u_2)\mathcal E_n P_2-u_2\mathcal E_n P_1^2.
$$
The determinant evaluation in §2 gives $\mathcal E_n e^{sP_1}=(1+s/n)^{n^2}$, hence $\mathcal E_n P_1^2=n^2-1$. The derivative with a quadratic insertion gives $\mathcal E_n P_2=\sum_{i<n}(J^2)_{ii}$ at zero by the differentiated norm formula (also valid for a vanishing insertion in the quotient). These diagonal entries are $a_i^2+b_i+b_{i+1}$, equal in reflected positions $i,N-1-i$. The full trace vanishes by nilpotence. Thus $\mathcal E_n P_2=0$. Cauchy's estimate for the remaining series on a smaller disk gives
$$
 \log A_n(t)=-\tfrac{\pi^2}{3}(n^2-1)t^2+O(n^2|t|^3).
$$
For small real $t$, $A_n$ is positive by reality and nonvanishing.

For (1a) the cubic coefficient is exactly $w_3\mathcal E_n P_3$, since the linear term vanishes and $\log U$ is even. The log-gamma series gives $3w_3=-2n\zeta(3)+\zeta(3,1/2)-\zeta(3,h)$. As before $\mathcal E_n P_3$ is the sum of the first $n$ diagonal entries of $J^3$. For row $i$ set $j=n-i$. The paths are three level steps or a step each way with a level step. Multiplying the diagonal entry by $n^3$ gives
$$
 (2j-1)^3+(j^2-n^2)(6j-1)+((j-1)^2-n^2)(6j-5)
 =5(j^4-(j-1)^4)+(1-6n^2)(j^2-(j-1)^2).
$$
Summing yields $\mathcal E_n P_3=-(n^2-1)/n$. Cauchy's bound starting one order later is $O(n^2|t|^4)$.

To finish, put $g_*=\Gamma(1/2)/\Gamma(h)$. In (2) choose $k$ free lines. Extracting the residues as in (3), applying (10), and dividing by $K e^{-\alpha L}T^{n^2}|A_n(t)|$, bounds the absolute contribution by
$$
 \frac{\pi^{d_r-d_n}}{k!}\frac{B_r}{B_n}T^{-k^2}
 X^{-k/4}e^{Cnk}\int
 \prod_l\left(
 [C(1+|v_l|)]^r|\Gamma(\lambda_l)|^N
 \left|\frac{\Gamma(1/2-\lambda_l)}{g_*\Gamma(h-\lambda_l)}\right|
 \frac{dv_l}{2\pi}\right)
 \prod_{j<l}|H(\lambda_j-\lambda_l)|.
$$
This uses $\binom nk r!/n!=1/k!$ and $r(N-r)=n^2-k^2$ as in ZC (14). Now
$$
 \frac{B_{n-k}}{B_n}=\prod_{l=0}^{k-1}\frac{(n+l)!}{(n-1-l)!}
 \le(2n)^{k^2},
$$
so the factorial and $T$ factors together cost at most one for $T\ge2n$. The beta integral bounds the normalized gamma ratio by its value at $v_l=0$, bounded uniformly by the real gamma ratio estimate. Stirling gives $|\Gamma(-1/4+i v)|\le C e^{-b|v|}$ for some $b>0$. Each free pair costs at most $|v_j-v_l|\le(1+|v_j|)(1+|v_l|)$. The power of $1+|v_l|$ is therefore at most $n-1$. Absorb it against half the decay by maximizing $\log(1+x)-b x$ for $x\ge0$. The integral is at most $e^{Cnk}$. For sufficiently large $C_0$, $L\ge C_0 n$ ensures $t$ in the required disk and the sum over $k\ge1$ is bounded by $\sum_{k\ge1}e^{-kL/8}$. Taking the real log proves (1) and (1a).

For the threshold conclusion, $T/L\to1$ when $L/n\to\infty$. The log of the ratio to the corrected prediction is
$\pi^2 t^2/3+(2\zeta(3)/3+O(1/n)+O(t))n^2t^3+O(e^{-cL})$.
Here $n^2t^3=n^5/T^3$. Its coefficient tends to a strictly positive constant, so the equivalence holds also for nonconvergent scaled lengths.

## Appendix. Check of the contour convention

For clarity, the following reproduces the ingredients of ZC §2 in the normalization needed above. We use classical spherical Plancherel on the real positive definite cone (Faraut and Korányi, *Analysis on Symmetric Cones*, Ch. XIV, and [Faraut and Wakayama](https://webusers.imj-prg.fr/~jacques.faraut/Faraut-Wakayama.pdf)). The invariant measure is $(\det Y)^{-2a}dY$ in independent coordinates. The spherical function at $s$ is the rotation average of the product of leading minors to successive differences of $s_j+(2j-n-1)/4$ with terminal next value zero. Opposite imaginary parameters are paired with density a constant times $\prod_{i<j}H(s_i-s_j)$ in $\prod d\Im s_i/(2\pi)$ by gamma reflection in the beta-product c-function.

With $b_0=(n-1)/4$ and $b>b_0$, Cholesky integration gives the transform of $e^{-\mathrm{tr}Y}\det(Y)^b$ as $\pi^{d_n/2}\prod_j\Gamma(b-b_0+s_j)$. Replacing the exponential by the indicator of $Y<I$ multiplies this by
$S(n+1)/(\sqrt{\pi}\prod_j\Gamma(2a+b-b_0+s_j))$.
Indeed in the product of cone gammas of shapes $b,2a$ use their matrix sum $CC^\top$ and first matrix $CVC^\top$, $C$ lower triangular. The congruence Jacobian is $\det(CC^\top)^{2a}$, the generalized power factors, and the exponent on $\det(I-V)$ is zero.

The Plancherel constant times $\pi^{d_n/2}$ is $D_n$. To check it apply the pairing to the exponential test with $b=b_0+u$ against itself and cancel $\pi^{d_n/2}$. The spatial side is $2^{-2nb}\prod_{j=0}^{n-1}\Gamma(2u+j/2)$. Divide by $\Gamma(u)^{2n} u^{(n+d_n)/2}$ and take $u\to\infty$. Duplication gives $2^{-d_n/2}(2\sqrt\pi)^{-n}$. On the spectral side set $s=i\sqrt u\,y$. The gamma product ratio for one coordinate tends to $e^{-y^2}$ in squared modulus and is bounded by $(1+y^2/(4u))^{-u}$ by the first $\lfloor u\rfloor+1$ factors of the Euler product. Each rescaled pair is bounded by and tends to the absolute difference. Dominated convergence at fixed $n$ and the [Gaussian Mehta integral](https://arxiv.org/abs/0710.3981) give $D_n 2^{-(n+d_n)/2}(2\pi)^{-n/2}\prod_{j=1}^n\Gamma(1+j/2)/\Gamma(3/2)$, yielding the stated constant.

Finally, the Gram matrix divided by $2^N$ is obtained by successive congruences with independent invariant Wishart factors of shape $n/2$ by Gaussian rotation invariance. Averaging over the intermediate rotation multiplies spherical transforms by triangular factorization. Pair the law after dilation by $X$ and tilt by $\det^{-b}$ with the tilted indicator above, $b=a-1/8$. Then $n/2-b-b_0=1/8$ and $b-b_0=1/2-1/8$. This gives (2) on setting $z=1/8+s$. For the pairing one may first restrict all but the last factor to compact spectral intervals. The last tilted factor has shape $b_0+1/8$ and is square integrable in the invariant measure. The restricted transforms are bounded by the unrestricted zero-frequency tilted integrals since $|\phi_s|\le\phi_0$ at imaginary $s$. The last gamma factors give integrable decay at fixed size. Removing the restrictions by domination on the spectral side and monotone convergence on the probability side justifies this step without assuming a finite mass for the tilt.
