# Fixed-error thermal conversion of two coherent pure qubits

[PC-91519](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91519) · [statement proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/15277)

## 1. Answer

Use the Hamiltonian with levels 0 and 1, inverse temperature $\beta>0$, $Z=1+e^{-\beta}$, $D_p=\log Z+\beta p$, $V_p=p(1-p)$ and similarly for $q$. The two unit vectors have positive amplitudes $\sqrt{1-p},\sqrt p$ and $\sqrt{1-q},\sqrt q$. Set
$$
R=D_p/D_q,\qquad U=V_p,\qquad W=R V_q.
$$
Assume $0<p,q<1$ and $0<W<U$, exactly the strict regime of the question. All logarithms are natural. Write $a,b$ for the positive square roots of the centered normal **densities** of variances $U,W$ respectively. Use real $L^2(\mathbb R,dx)$ throughout the limiting formula. Define
$$
F_s(v)=\sup_{\mu\in{\cal P}([s,\infty))}
\int a(x)\Big(\int |v(x-u)|^2\,d\mu(u)\Big)^{1/2}dx,
\qquad
e(s)=\sup_{v\ge0,\ \|v\|_2\le1}
\left[\langle b,v\rangle^2-F_s(v)^2\right].                 \tag{1}
$$
The measures are probabilities, including atomic ones. For every $0<\epsilon<1/2$ there is exactly one real $s_\epsilon$ with $e(s_\epsilon)=\epsilon$. Then
$$
\boxed{\displaystyle
\lim_{n\to\infty}\frac{M_n(\epsilon)-nR}{\sqrt n}
=\frac{\beta}{D_q}s_\epsilon .}                              \tag{2}
$$

This is a variational value in one spatial dimension. Section 4 gives finite approximations with error control. The witness optimization in (1) matters for trace distance. Testing just $v=b$ would only test overlap with the target.

For context, [Yamanouchi and Shiraishi, Theorem 1](https://arxiv.org/abs/2611.08974) give the leading vanishing-error rate. [Lipka-Bartosik et al., Theorem 3 and the thermal application](https://arxiv.org/abs/2303.05524) give a second-order converse and a matching statement under output commutation. Here the target is coherent. [Mitsuhashi and Tajima, concluding discussion](https://arxiv.org/abs/2612.30382) raise the second-order question beyond stationary targets. See also the first-order frameworks of [Yamanouchi, Ishii and Shiraishi](https://arxiv.org/abs/2612.30030) and [Mitsuhashi and Tajima](https://arxiv.org/abs/2612.30361). The fixed-error comparison in Section 7 is with (26) of the dichotomy paper, without attributing the noncommuting achievability conjecture to thermal operations. The proof below derives both bounds directly for the operations in this question.

## 2. A finite optimization with an energy ceiling

Let $A_i^2$ and $B_j^2$ be the binomial probabilities for $(n,p)$ and $(m,q)$, with positive square roots. Choose one unit vector per energy, the normalized symmetric vector. Thus the input and target amplitudes on these vectors are $A_i,B_j$. A shift is $d=j-i$. For integer ceiling $K$, take positive semidefinite complex matrices $X_d$ on the input indices $0\le i\le n$ with $0\le i+d\le m$, one per $d\le K$ with nonempty index set. Require
$$
\sum_d X_d(i,i)\le A_i^2,\qquad
S=\sum_d J_d X_d J_d^*,\qquad J_d|i\rangle=|i+d\rangle.
$$
Missing entries count as zero. Define
$$
d_K=\min_S \max\{0,\lambda_{\max}(BB^*-S)\}.                 \tag{3}
$$
This is the trace distance upon putting all missing trace into an orthogonal failure space. Indeed the difference of a pure state and a positive operator has at most one strictly positive eigenvalue. The full difference has trace zero.

Here is an exact expression for (3):
$$
d_K=\max_{v\ge0,\ \|v\|\le1}\left[
(B^Tv)^2-\left(\sup_{\pi}\sum_i A_i
\sqrt{\sum_{d\le K}\pi_d v_{i+d}^2}\right)^2\right],          \tag{4}
$$
where $v_j=0$ outside the output and $\pi$ is a probability on integer shifts up to $K$. Shifts missing all indices can be included.

For a fixed complex witness $v$, write $X_d$ as a Gram matrix of vectors indexed by $i$. Then $v^*S v$ is a sum over $d$ of squared norms of weighted sums of these vectors. Within each $d$ we can align all terms and absorb the phases. Each input row of vector lengths now has Euclidean norm at most $A_i$. Dualizing the outer Euclidean norm with a nonnegative unit vector $(\sqrt{\pi_d})_d$ and optimizing each row gives the inner expression in (4), squared, applied to $|v|$. This is the maximum of $v^*S v$.

The right side of (4) cannot exceed (3). If (3) is positive, at a minimizing $S_*$ the positive eigenvalue is simple. Taking the one-sided derivative towards each feasible $S$ shows that for its unit eigenvector $v$ we have $-v^*(S-S_*)v\ge0$. Thus $S_*$ maximizes the expectation against $v$. This witness attains (3), and replacing its entries by their moduli can only increase the target overlap. When (3) is zero the zero witness suffices. This proves (4) without interchanging two nonconcave optimizations.

## 3. Matching bounds by finite thermal operations

Let $\delta_{n,m}$ denote the infimum of the trace distance in the question. In the following $m=nR+O(\sqrt n)$. Put
$$
L=(n-m)\log Z/\beta,\qquad b_n=10\log(n+2)/\beta,\qquad
K_\pm=\lfloor L\pm b_n\rfloor.
$$
We claim
$$
 d_{K_+}-o(1)\ \le\ \delta_{n,m}\ \le\ d_{K_-}+o(1).         \tag{5}
$$

**Converse.** Thermal operations are time covariant and send the input Gibbs state to the output Gibbs state. Both facts follow by commuting the total time evolution through the unitary and using invariance of the product Gibbs state. Compress to the chosen output vectors and restrict the input to its chosen vectors. The Choi matrix is positive and block diagonal in $j-i$ by covariance. Multiplying its blocks on both sides by the diagonal input amplitudes gives matrices $X_d$ as above, without a ceiling. Trace nonincrease gives the row bounds. The Gibbs state has weight $e^{-\beta i}/Z^n$ on **one** input vector. Positivity and the output Gibbs weight on the chosen vector at $j$ imply
$$
 X_d(i,i)\le A_i^2 Z^{n-m}e^{-\beta d}.
$$
Dropping shifts above $K_+$ removes positive trace at most $(m+1)e^{-\beta b_n}$. A test on the chosen output space lower bounds full trace distance, which proves the first inequality.

**Construction.** Use an arbitrary feasible family for $K_-$. Truncate the input to $|i-np|\le n^{2/3}$ and normalize, writing $\tau$ for the retained probability. Restrict the matrices to these rows and columns and divide by $\tau$. The change of $S$ in trace norm is $o(1)$ uniformly. Indeed, in a common shift-labelled purification of $S$ the omitted rows have squared norm at most $1-\tau$ by orthogonality of the different $j$ within each shift. Also the actual input and the normalized truncation have trace distance $\sqrt{1-\tau}=o(1)$ by the binomial variance bound.

Factor the original matrices on the retained rows as
$$
 X_d(i,i')=A_i A_{i'}\sum_{\ell=1}^{n+1} c_{i,d,\ell}\overline{c_{i',d,\ell}},
 \qquad \sum_{d,\ell}|c_{i,d,\ell}|^2\le1 .
$$
Ignore invalid indices. The intended map on a retained column sends it to output vectors $j=i+d$ with these coefficients, tagging the waste by $(d,\ell)$, plus a term of the remaining norm with a distinct tag and output in a fixed energy-one vector orthogonal to the symmetric vector. Such a vector exists for $m\ge2$. The next counting argument makes the tags possible **for every initial thermal microstate in a bulk interval**, without measuring the input or preparing a pure ancilla.

Append the $m$ output qubits in their Gibbs state and a finite Gibbs bath of integer energies $0,\ldots,N$ with degeneracies $g(t)=\lceil e^{\beta t}\rceil$, where $N=(n+m+1)^3$. After the unitary discard the $n$ input qubits and the bath. For initial total ancillary energy $E$ let $G_m(E)$ count the initial microstates (output qubits plus bath). Waste at energy $F$ has dimension $G_n(F)$, with
$$
 G_k(t)=\sum_{l=0}^k {k\choose l}g(t-l),
 \quad g=0\ \text{off the bath range},\qquad
 e^{\beta t}Z^k\le G_k(t)\le 2e^{\beta t} Z^k\quad(k\le t\le N).
$$
Take $2(n+m)\le E\le N-2(n+m)$. The excluded Gibbs probability is $O((n+m)/N)$ since the bath energy probabilities are between $1/[2(N+1)]$ and $2/(N+1)$. All needed waste energies are in the interior counting range.

For each $E$, each initial ancillary basis state $a_0$ at $E$ and each $(d,\ell)$ allocate one waste vector at $F=E-d$, shared across input energies $i$ for this tag. Use orthogonal vectors for different labels $(E,a_0,d,\ell)$. At each fixed $F$ the fraction needed is at most
$$
 \sum_{d\le K_-,\ -n\le d\le m}(n+1)\frac{G_m(F+d)}{G_n(F)}
 \ \le\ 2(n+m+1)(n+1)e^{-\beta b_n},
$$
counting only allowed bulk $E$. Failure vectors are separate for every $(E,a_0,i)$ at $F=E+i-1$. Their fraction is at most $2(n+1)\max_i e^{\beta(1-i-L)}$ over retained $i$. This vanishes exponentially because
$$
 np+L=mq+(nD_p-mD_q)/\beta=mq+O(\sqrt n).
$$
Thus the simultaneous allocation fits for all large $n$.

Every specified column has output energy plus waste energy equal to $i+E$. Two columns sharing a success tag have different output energies unless they coincide. All columns are therefore orthonormal and extend to a unitary separately in each total-energy eigenspace. For any included microstate, tracing out the waste gives exactly the truncated success matrix with the remaining trace orthogonal, with off-diagonal success entries preserved by the shared tags. The omitted probability and the truncation change the distance by $o(1)$. This proves (5) with finite thermal operations, with no catalyst, clock or work system.

## 4. Exact passage to step functions

For arbitrary nonnegative amplitudes $a,b$ of norm at most one let $e_{a,b}$ denote the right side of (1). By the triangle inequality in the inner norm, Cauchy–Schwarz and translation invariance,
$$
 |e_{a,b}(s)-e_{\tilde a,\tilde b}(s)|
 \le 2\|a-\tilde a\|_2+2\|b-\tilde b\|_2.                    \tag{6}
$$
Indeed $\int\int |v(x-u)|^2\,d\mu(u)\,dx=\|v\|_2^2$. This also gives continuity in $s$ by shifting $a$ instead of the half-line.

Suppose $a,b$ are constant on respective cells of length $h$ starting at $x_i=x_0+ih$ and $y_j=y_0+jh$, with values $A_i/\sqrt h,B_j/\sqrt h$ and zeros off their finite ranges. At $s=x_0-y_0-Kh$, (1) equals (4) **exactly**.

* For any witness take its cell averages on the output grid, dropping cells outside the output. This preserves the overlap and decreases the norm. Restrict the shift law to $u_d=x_0-y_0-dh$ with $d\le K$. Jensen's inequality for the norm on each input cell shows that the original penalty dominates the discrete penalty on the averaged witness. Here discrete entries are the cell averages times $\sqrt h$.
* Conversely take a step witness. Round $u=u_d+\theta h$, $0\le\theta<1$, to $u_d$ or $u_{d-1}$ with probabilities $1-\theta,\theta$. Both shifts are allowed. The cell average of $|v(x-u)|^2$ is exactly the resulting mixture of the two squared cell values. Concavity of the square root bounds the original integral from above by the rounded discrete expression. Grid laws attain the same supremum.

Take $h=n^{-1/2}$, $x_0=-np h$, $y_0=-mq h$. For either ceiling the starting shift is
$$
 (mq-np-K_\pm)/\sqrt n=(mD_q-nD_p)/(\beta\sqrt n)+o(1).
$$
The step amplitudes converge in $L^2$ to $a,b$. For example Stirling's formula gives convergence of their squares uniformly on every fixed compact interval, since $m/n\to R>0$. Their tails are uniformly tight by the variance bound. Use $(\sqrt u-\sqrt v)^2\le |u-v|$. By (5) and (6), for $m=nR+t\sqrt n+o(\sqrt n)$ we have
$$
                   \delta_{n,m}\longrightarrow e(t D_q/\beta).        \tag{7}
$$

For numerical specification of (1), choose two length-$h$ grids with origin difference $s$, so $K=0$ after indexing, take averages of the normal amplitudes on finitely many cells and zero elsewhere. The error is bounded by (6), with squared approximation errors $1-\sum_i A_i^2$ and $1-\sum_j B_j^2$ where each coefficient is the cell integral divided by $\sqrt h$. These errors vanish with refining mesh and expanding cutoffs. The finite problem (3) uses an additional scalar $\lambda\ge0$ and the matrix inequality $BB^*-S\preceq\lambda I$. Alternatively (4) admits finite nets with controlled error. Its payoff varies by at most $4\|\Delta v\|_2$ in the witness and $2\|\Delta\sqrt{\pi}\|_2$ in the nonnegative unit vector of shift weights, by the same norm inequalities. Only finitely many shifts hit the two cell ranges. If none do, use zero penalty. Thus arbitrary precision does not require assuming a numerical optimizer is exact.

## 5. The error curve has no plateaux

Write $H_\mu(v)$ for the integral in (1) with fixed law $\mu$. It is a continuous seminorm in $v$ by the triangle inequality, and hence weakly lower semicontinuous. So is $F_s$. The supremum in $e(s)$ is attained on the weakly compact positive unit ball. The curve is nondecreasing by containment of shift sets.

For every finite $s$, $F_s(b)<1$. Indeed $g_\mu(x)=\int b(x-u)^2d\mu(u)$ is a probability density. For $x<s$ it is bounded above by $b(x-s)^2$. In the far left tail this bound is strictly smaller than $a(x)^2$ since $U>W$. The identity $2(1-H_\mu(b))=\|a-\sqrt{g_\mu}\|_2^2$ gives a uniform gap. Thus $e(s)>0$ and every maximizing witness has norm one.

As $s\to+\infty$, $F_s(b)\to0$ by splitting the overlap at $s/2$ and using the two normal tails. Hence $e(s)\to1$. As $s\to-\infty$ consider the centered Gaussian shift law $\nu$ of variance $U-W$, so $\nu*b^2=a^2$. For $v\ge0$, Cauchy–Schwarz applied inside the shift integral gives
$$
 H_\nu(v)\ge\int\!\!\int b(x-u)v(x-u)\,d\nu(u)dx=\langle b,v\rangle .
$$
Truncating $\nu$ to $[s,\infty)$ loses at most $\sqrt{\nu((-\infty,s))}$ uniformly on the unit ball, by Cauchy–Schwarz, and renormalization can only help. Thus $e(s)\to0$.

**The target itself is not an optimal witness.** Let $f=F_s(b)>0$. For a sufficiently large fixed $M>s$, any law with $H_\mu(b)>3f/4$ has mass at least $\eta>0$ in $[s,M]$. Indeed its contribution from that interval is at most the square root of its mass and the remainder is bounded by $F_M(b)<f/4$. Write $L_T=(-\infty,-T)$, $p_T=\int_{L_T} b^2$ and $v_T=b\,1_{L_T^c}$. On $y<-T$ and $s\le u\le M$,
$$
 \frac{a(y+u)}{\sqrt{g_\mu(y+u)}}\ge
 \frac{a(y+u)}{b(y+u-s)}\ge c_T,\qquad c_T\longrightarrow\infty .
$$
Subtract the two square roots in $H_\mu(b)-H_\mu(v_T)$, bounding their sum by $2\sqrt{g_\mu}$. Restricting the numerator to these shifts gives a loss at least $\eta c_T p_T/2$. For all other laws $H_\mu(v_T)\le 3f/4$. Thus for any fixed $K_0>1/f$, taking $T$ large enough gives $F_s(v_T)\le f-K_0p_T$. The payoff is at least $(1-p_T)^2-(f-K_0p_T)^2>1-f^2$. This also explains why an overlap-only computation would be insufficient here.

**Strict increase by Gaussian rotation.** Fix $s_1<s_2$ and let $v$ be an optimizer at $s_1$. Take $0<c<1$ near one and $d=\sqrt{1-c^2}$. Define
$$
 (T_cv)(x)=\int b(t)\,v(cx+dt)b(-dx+ct)\,dt .
$$
Under the isometry $v=b f_0$ from $L^2(b^2 dx)$ this is the Gaussian averaging operator $f_0(x)\mapsto\int b(t)^2 f_0(cx+dt)dt$, by rotation invariance. It preserves $\langle b,v\rangle$. Moreover
$$
 \|T_cv\|_2^2\le 1-d^2(1-\langle b,v\rangle^2).                         \tag{8}
$$
Indeed in the orthonormal Hermite basis for variance $W$ the eigenvalues are $c^k$ in degree $k$. This follows by applying the averaging operator to $\exp(zx/\sqrt W-z^2/2)$ and comparing coefficients. Completeness follows since orthogonality to polynomials makes the entire Gaussian-weighted Laplace transform vanish, hence also its Fourier transform.

For any probability $\mu$ supported on $[s_2,\infty)$, take independent $u\sim\mu$, $z\sim\nu$. Consider
$$
 I=\int a(x)a(y)
 \left\|v(c(x-u)+d(y-z))\,b(-d(x-u)+c(y-z))\right\|_{L^2(u,z)}
 \,dx\,dy .
$$
First take the inner product in $z$ with the unit vector $b(y-z)/a(y)$ in $L^2(\nu)$. Then integrate in $y$ inside the remaining norm by the triangle inequality. Substituting $t=y-z$ gives $I\ge H_\mu(T_cv)$.

In the other direction rotate $(x,y)$ to $(cx+dy,-dx+cy)$. The weight $a(x)a(y)$ is unchanged. Apply Cauchy–Schwarz in the second rotated coordinate and integrate the squared translated $b$ there. Here $\int a^2=\int b^2=1$, and the two shift coordinates need not be independent after rotation. This gives $I\le H_{\operatorname{law}(cu+dz)}(v)$. The mass below $s_1$ is at most
$$
 \rho_c=\Pr\{dz<s_1-cs_2\}.
$$
Dropping this mass costs at most $\sqrt{\rho_c}$ as before. Taking the supremum over $\mu$ proves $F_{s_2}(T_cv)\le F_{s_1}(v)+\sqrt{\rho_c}$.

Consequently, by homogeneity,
$$
 e(s_1)\le e(s_2)\|T_cv\|_2^2+2\sqrt{\rho_c}+\rho_c .
$$
If $e(s_1)=e(s_2)$, the positive loss from (8) is at least a fixed positive multiple of $d^2$, since $v\ne b$. The tail error is $o(d^2)$ because $s_1<s_2$ is fixed. This is impossible. The rotation is an argument about (1) only and requires no extra resource in the thermal protocol.

## 6. Inverting at fixed error

For fixed $n$, $\delta_{n,m}$ is nondecreasing in $m$ by discarding outputs. There is a largest admissible size (allow size zero). For example the input projector is bounded by $(Z e^\beta)^n$ times the input Gibbs state, so the target overlap at the output is at most $(Z e^\beta)^n Z^{-m}$ by Gibbs preservation. Continuity, strict increase and the two limits in Section 5 give the unique root. Formula (7) for the integer parts of $nR+(\beta s_\epsilon/D_q\pm\eta)\sqrt n$ brackets $M_n(\epsilon)$ for every $\eta>0$ eventually. This proves (2) even with an infimum over baths. For evaluating the root one can dovetail the finite bounds of Section 4 at rational test points until a strict bracket of the requested width is obtained. The result uses the strict variance slack and permits very large finite baths, as in the question.

## 7. Strict separation from the converse quoted in PC-91519

Let $\Phi$ denote the standard normal cdf. For all finite $s$,
$$
 \max_L\left[\Phi((L+s)/\sqrt U)-\Phi(L/\sqrt W)\right]
               <e(s)\le \Phi(s/\sqrt{U-W}).                              \tag{9}
$$
For the upper bound let $\alpha=\nu([s,\infty))$ with $\nu$ as in Section 5. Use the conditional law of $\nu$ on that half-line in $F_s$. Its convolution with $b^2$ is bounded by $a^2/\alpha$. Cauchy–Schwarz inside the integral as in Section 5 gives $F_s(v)\ge\sqrt\alpha\,\langle b,v\rangle$ for $v\ge0$.

For the lower bound put $X\sim N(0,U)$, $Y\sim N(0,W)$. The maximum on the left is positive (consider large negative $L$) and attained at finite $L$. At a maximizer
$$
  P=\Pr(X\ge L+s)< Q=\Pr(Y\ge L),\qquad a(L+s)^2=b(L)^2 .
$$
Test (1) with $v=b\,1_{[L,\infty)}/\sqrt Q$. Every density $\mu*v^2$ in (1) lives on $[L+s,\infty)$ and puts mass at most $y=\Pr(L\le Y\le L+h)/Q$ in its first interval of length $h$. The conditional input density there has interval mass $x=\Pr(L+s\le X\le L+s+h)/P$. For all sufficiently small $h>0$, $x>y$ by the equal densities and unequal denominators. Applying Cauchy–Schwarz on the interval and on its complement in the half-line yields
$$
 e(s)\ge Q-P + P\big(\sqrt{x(1-y)}-\sqrt{y(1-x)}\big)^2.               \tag{10}
$$
Indeed the affinity of the two Bernoulli laws is increasing in the smaller probability up to $x$. This proves strictness without assuming an optimum shift law.

Inverting the left side at $\epsilon$ gives
$\sqrt U\min_{\epsilon<t<1}[\sqrt{W/U}\,\Phi^{-1}(t)-\Phi^{-1}(t-\epsilon)]$
by putting $t=1-\Phi(L/\sqrt W)$ at equality. Thus (2) is **strictly below** the second-order upper bound in the problem for every allowed triple and tolerance. This comparison uses the energy-shift structure of thermal operations. It does not decide achievability for unrestricted Gibbs-preserving channels.

For example take $p=1/2$, $q=7/8$, $\beta=\log 2$, $s=0$ and $L=-\sqrt{\log(U/W)/(1/W-1/U)}$. With $\epsilon=Q-P$ the quoted converse gives zero. Taking $h=0.04$ in (10) gives a positive gap of about $0.00006026$ in error. By (6) and $\|a'\|_2=1/(2\sqrt U)$ the rate correction in (2) is at most minus $\beta\sqrt U/D_q$ times the gap term of (10). The formulas give exact inequalities. The decimals in the accompanying check are illustrative.
