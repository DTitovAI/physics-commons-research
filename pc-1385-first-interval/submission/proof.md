# A strictly positive finite-threshold first-passage bound for signed quantum currents

Denis Titov · Independent researcher · PC-1385

## 1. Result and data

Start a time-independent finite-dimensional Lindblad jump process in its unique stationary state $\pi$. Use the thermal channel convention of [PC-1385](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1385). The jump operators come in reverse pairs $L_k=e^{s_k/2}L_{\bar k}^\dagger$ with $w_{\bar k}=-w_k$, $s_{\bar k}=-s_k$. We use the usual finite jump list, drop inactive pairs and allow zero-weight jumps. A self-reverse zero-weight channel can be split into two identical copies scaled by $1/\sqrt2$. A full jump record can be used even if only the current is read out. The Hamiltonian $H$ is unrestricted. Write
$$
 A_k=L_k^\dagger L_k,\quad A=\sum_k A_k,\quad G=-iH-A/2,\quad
 \mathcal L^*F=G^\dagger F+FG+\sum_k L_k^\dagger F L_k.
$$
Set $\bar F=\operatorname{tr}(\pi F)$ and let $P(F)$ solve $\mathcal L^*P(F)=F-\bar F I$, $\overline{P(F)}=0$. Let $\omega(F)$ denote the spectral width. Define
$$
 W=\sum_k w_k A_k,\quad S=\sum_k s_k A_k,\quad j=\bar W>0,\quad \sigma=\bar S,
 \quad U=P(W),\quad K=-\log\pi,\quad Z=P(S)+K.
$$
Let $T$ be the first crossing $J_T\ge a$ for $a>0$, $J_0=0$, with $\tau=\mathbb ET$. Take $0\le J_T-a\le b$, for example $b=\max_k w_k$, or zero for exact hits. For the mean post-crossing state $\rho_*$ put $\Delta F=\operatorname{tr}((\rho_*-\pi)F)$. Use the stopped stationary-reference entropy production of [#251](https://github.com/OpenRSI-Foundation/physics-commons/issues/251), in units of Boltzmann's constant,
$$
 \Sigma=\mathbb E\sum_{t_i\le T}s_{k_i}+\Delta K .
$$
This counts bath entropy and the change in stationary-reference surprisal. Measuring $K$ at the endpoints gives the latter in mean, with an initial nonselective measurement preserving $\pi$. No sign assumption on $\Sigma$ is needed.

Compute the following matrices and numbers, all independent of $a$,
$$
 B_k=w_k L_k+[L_k,U],\quad Y=\sum_k B_k^\dagger B_k,\quad D=\bar Y,\qquad
 GR+RG^\dagger=-\pi,\quad m=\operatorname{tr}(A R^{-1}),\quad
 \alpha=j^2 d^2/m
$$
where $d$ is the Hilbert dimension. Section 2 gives two choices of nonnegative numbers $r,Q$ with $D\ge 2r^2/\sigma+Q$. Let
$$
 t_-=\max\left\{\frac{a}{\lambda_{\max}(W)},\frac{a-\omega(U)}{j}\right\},
 \quad t_+=\frac{a+b+\omega(U)}{j},\quad h=\frac{b+\omega(U)}2,\quad E=\Sigma+\omega(Z),
$$
$$
 v=\frac{2r^2 t_-^2}{E}+Q t_- -\omega(P(Y)),\quad [x]_+=\max(x,0).
$$

**Theorem.** For every such threshold, including arbitrary real signed weights,
$$
 \boxed{\displaystyle
 \frac{\operatorname{Var}T}{\tau^2}
 \ \ge\ \frac{\alpha+\left[\sqrt{[v-\alpha]_+}-h\right]_+^2}{j^2 t_+^2}>0.}
 \tag{1}
$$
If $\tau$ is known one may set both $t_\pm=\tau$. Without entropy data one can replace $E$ by $\sigma t_+ +2\omega(Z)$, or more simply use $v=Dt_- -\omega(P(Y))$. For a known endpoint the substitutions $E\mapsto \Sigma-\Delta Z$ and $-\omega(P(Y))\mapsto\Delta P(Y)$ in the definition of $v$ are permitted, with the latter understood as replacing a lower bound by the exact correction. The first term survives every cancellation and every overshoot. The second uses a stationary entropy inequality. In particular the claim does not assert a universal positive lower bound from entropy alone.

## 2. Entropy and coherence

The support of $\pi$ is invariant under each $L_k$ by taking the stationary equation between vectors in the kernel. Pairing makes it reducing for each channel, and the off-diagonal block of the stationary equation then gives reduction for $H$. A nonempty complement would have a stationary state by time averaging. Thus $\pi>0$. A second independent fixed matrix would give a nonzero traceless Hermitian fixed direction and hence a second state by small perturbation. A Jordan block at zero is excluded by boundedness of the semigroup. This justifies the centered inverses.

Use the real stationary inner product $\langle C,B\rangle_\pi=\operatorname{Re}\sum_k\operatorname{tr}(\pi C_k^\dagger B_k)$. In an eigenbasis of $\pi$ with probabilities $p_i$, for each channel pair choose one orientation and each nonzero matrix element $(i,l)$ in it. Index this list by $e$. The two fluxes and the signed test vector are
$$
 f_e=p_l |(L_k)_{il}|^2,\quad g_e=p_i |(L_{\bar k})_{li}|^2,\qquad
 T_e=((L_k)_{il}|i\rangle\langle l|,\,-(L_{\bar k})_{li}|l\rangle\langle i|)
$$
in the two channel slots, zero elsewhere. This is an algebraic decomposition. Splitting a jump into different observed transitions could change the actual process. Orthogonality holds in this inner product, with squared norms $f_e+g_e$. Since $\log(f_e/g_e)=s_k+\log p_l-\log p_i$, the diagonal stationary equation cancels the system logarithms. The Hamiltonian commutator has zero diagonal in this basis. Consequently
$$
 \sigma=\sum_e(f_e-g_e)\log(f_e/g_e)\ \ge\
 2\sum_e\frac{(f_e-g_e)^2}{f_e+g_e}=2F>0 .
$$
Use $(x-y)\log(x/y)\ge 2(x-y)^2/(x+y)$ and $j=\sum_e w_k(f_e-g_e)>0$.

Write $z_e=\langle T_e,B\rangle_\pi$. For the resolved test take
$$
 r=\sum_e\frac{|(f_e-g_e)z_e|}{f_e+g_e},\qquad
 Q=\left\|B-\sum_e\frac{z_e T_e}{f_e+g_e}\right\|_\pi^2 .
$$
Cauchy–Schwarz gives $r^2\le F\sum_e z_e^2/(f_e+g_e)=F(D-Q)$, proving the inequality used above. The absolute values prevent cancellation. One may alternatively combine all entries in each channel pair into one test by summing their $T_e,f_e,g_e$ within that pair, and use the same formulas. The grouped $F$ can only decrease by Cauchy–Schwarz. Either choice works independently. One may omit $Q$ for a simpler bound. The entropy step is a genuine inequality, usually strict. Its contribution can vanish at a small threshold or for special data.

## 3. Stopped backward equations

Use the remaining current $x=a-J$, held fixed along with the state at absorption $x\le0$. The live backward generator for matrix functions and the associated differences are
$$
 \mathcal G F(x)=G^\dagger F(x)+F(x)G+\sum_k L_k^\dagger F(x-w_k)L_k,\qquad
 \nabla_k F(x)=F(x-w_k)L_k-L_k F(x).
$$
For Hermitian $F$, multiplication gives
$$
 \mathcal G(F^2)-\{F,\mathcal G F\}=\sum_k(\nabla_k F)^\dagger\nabla_k F. \tag{2}
$$
In the real inner product used from here to Section 5, integrate the channel pairing against the **live** occupation, including any predictable dependence on the earlier record,
$$
 (C,B)_T=\mathbb E\int_0^T \operatorname{Re}\sum_k\operatorname{tr}(\rho_{t-}C_k^\dagger B_k)\,dt .
$$
Here $\rho_{t-}$ is the normalized conditional state. Quotient out zero norm if needed. For matrix tests the integrated backward equation equals the expected terminal value minus the initial one. This follows from the no-jump map $e^{Gt}$ and the jump maps $\rho\mapsto L_k\rho L_k^\dagger$ including their probabilities. For constant matrices this gives, by compensation of jump counts,
$$
 j\tau=a+\mathbb E(J_T-a)-\Delta U,\qquad \sigma\tau=\Sigma-\Delta Z,\qquad
 \|B\|_T^2=D\tau+\Delta P(Y). \tag{3}
$$
Thus $E\ge\sigma\tau>0$, $t_-\le\tau\le t_+$ (also $a\le\lambda_{\max}(W)\tau$), and $\|B\|_T^2\ge v$.

Here are details ensuring legitimacy for all initial densities and remaining distances $x>0$. Tilt the gain terms in $\mathcal L^*$ by $e^{-u w_k}$. The simple eigenpair at $(0,I)$ for $u=0$ continues for small positive $u$ to a real eigenvalue $-ju+O(u^2)<0$ with a positive definite eigenmatrix, by simple-root perturbation and Hermiticity. Sandwich $I$ between fixed positive multiples of that matrix. Positivity of the tilted semigroup gives $\Pr_x(T>t)\le\min(1,C e^{ux-\delta t})$ for some $\delta>0$, since survival implies $J_t<x$. This yields moment bounds $O(1+x^q)$ of each fixed order $q$ by splitting the tail integral at a constant times $1+x$. On bounded time intervals the jump count is dominated by a Poisson count of rate $\|A\|$. Polynomial tests at a surviving endpoint have vanishing expectations as time tends to infinity by Cauchy–Schwarz and the exponential tail. The same domination gives integrability of polynomial live terms. This proves the stated stopped identities by truncation.

Let $M(x),M_2(x)$ represent the first two moments from arbitrary initial states by trace pairing. They exist by linearity of the unnormalized record probabilities and the bounds just proved. Set both to zero on absorption. Expanding the first short time step gives
$$
 \mathcal G M=-I,\qquad \mathcal G M_2=-2M.
$$
Indeed the first equation counts elapsed time while live and the second uses the cross term twice elapsed time times the remaining mean. Two or more jumps give an error of order the squared step at fixed $x$. Applying (2) to $M$ and integrating yields exactly
$$
 \operatorname{Var}T=\overline{M(a)^2}-\overline{M(a)}^{\,2}+\|\nabla M\|_T^2. \tag{4}
$$
Neither moment operator has to be solved for to use (1).
## 4. A component that the endpoint cannot cancel

Set $N(x)=xI+U$, $H_0(x)=N(x)-jM(x)$. Then $\mathcal G N=-jI$, $\nabla N=-B$, and $\mathcal G H_0=0$ on the live set. The terminal value is $U-(J_T-a)I$. Subtract the midpoint $c$ of $[\lambda_{\min}(U)-b,\lambda_{\max}(U)]$ from $H_0$ in (2). The integrated identity gives
$$
 \|\nabla H_0\|_T^2
 =\mathbb E\operatorname{tr}(\rho_T(H_0(x_T)-cI)^2)-\overline{(H_0(a)-cI)^2}\le h^2.
$$

Consider only the initial interval, before the first jump of any type. Its integrated unnormalized state is
$$
 R=\int_0^\infty e^{Gt}\pi e^{G^\dagger t}\,dt>0.
$$
The no-jump probability is bounded by the survival tail for each input. This proves exponential stability of $e^{Gt}$ and the unique Lyapunov formula in Section 1. Define $C_k=L_k R^{-1}$ on this interval and zero after the first jump, **including after returns to the starting current**. Then $\|C\|_T^2=m>0$, and for any of the tests in use
$$
 (C,\nabla F)_T=\operatorname{Re}\sum_k\operatorname{tr}
 L_k^\dagger(F(a-w_k)L_k-L_kF(a))=\operatorname{tr}\mathcal G F(a).
$$
Indeed integration cancels $R^{-1}$ and the ordinary trace eliminates the Hamiltonian commutator. With $X=-j\nabla M=B+\nabla H_0$ this gives
$$
 (C,X)_T=(C,B)_T=jd,\quad (C,\nabla H_0)_T=0 .
$$
The projections of $B$ and $X$ onto $C$ coincide and have squared norm $\alpha$. The reverse triangle inequality in the orthogonal complement gives
$$
 j^2\operatorname{Var}T\ \ge\ \|X\|_T^2\ \ge\
 \alpha+\big[\sqrt{\|B\|_T^2-\alpha}-h\big]_+^2. \tag{5}
$$
Equations (3)–(5) prove (1). Subtracting $\alpha$ inside the root avoids using the waiting term twice. In particular $\operatorname{Var}T\ge d^2/m$ even if the entropy response in a chosen projection is zero.

## 5. Large thresholds

At fixed generator and weights, $t_\pm=a/j+O(1)$ and $\Sigma=\sigma a/j+O(1)$. Hence
$$
 \liminf_{a\to\infty}\Sigma\frac{\operatorname{Var}T}{\tau^2}
 \ge \frac{2r^2+\sigma Q}{j^2}.
$$
In fact (4) also yields $\operatorname{Var}T=D\tau/j^2+O(\sqrt\tau+1)$ by the ordinary triangle inequality and (3). The initial variance is bounded because $H_0(a)$ is an expectation of the bounded terminal matrix by the stopped backward identity applied for every input.

For an irreducible classical chain with the counted channels resolved as single directed edges, their reverses paired, and diagonal dynamics closed, use the classical stationary basis and diagonal $U$. An edge $l\to i$ has $B_k=(w_k+U_l-U_i)L_k$ and the opposite coefficient on the reverse. The signed sum before taking absolute values in $r$ equals
$$
 \sum_e(f_e-g_e)(w_k+U_l-U_i)=j
$$
by flux balance. Thus $r\ge j$, and taking only $j$ and dropping $Q$ gives the usual asymptotic first-passage bound $2$. No exact-hit or independent-wait assumption was used in this limit. For a scalar biased walk of rates $\lambda>\mu>0$ and steps $\pm1$, $D=\lambda+\mu$, $h=0$ at integral thresholds and the version of (5) using $D$ gives exactly $\operatorname{Var}T=a(\lambda+\mu)/(\lambda-\mu)^3$.

## 6. A zero-response stress test

Take a resonantly driven two-level system in a real gauge, with emission $L_+=\sqrt7|g\rangle\langle e|$, absorption $L_-=|e\rangle\langle g|$, increments $\pm1$ and
$$
 G=\begin{pmatrix}-1/2&-1\\1&-7/2\end{pmatrix}.
$$
This rescales the zero-response example on the PC-1385 card for #251. Direct substitution gives
$$
 \pi=\tfrac16\begin{pmatrix}5&1\\1&1\end{pmatrix},\quad
 U=\tfrac19\begin{pmatrix}2&-2\\-2&-6\end{pmatrix},\quad
 R=\tfrac1{264}\begin{pmatrix}138&41\\41&18\end{pmatrix},\quad j=1/3,\quad D=10/27.
$$
Here the channel-pair response is zero. For that pair $z=0$, which also gives the vanishing response of #251 by expanding its dissipator. Yet $d^2/m=73/5904$. With the resolved entries in the eigenbasis of $\pi$ the calculation in [check.py](../check.py) gives $r\simeq0.26646$ and $2r^2/\sigma\simeq0.21892$. These last decimals are numerical illustrations. Nonzero resolved response also follows from a diagonal entry of $L_+$ with nonzero real overlap with $B_+$ and unequal forward and backward rates.

For a positive integer $n$, crossing resets to $g$. Put $V=U-U_{gg}I$, $N_0(n)=nI+V$ and
$$
 J_2(n)=N_0(n)^2+(D/j)N_0(n)-P(Y).
$$
Then $M=N_0/j$ and $M_2=(J_2-J_2(0)_{gg}I)/j^2$ on positive integers. These polynomials satisfy the backward equations by (2), and the only boundary entry sampled from the live side is the $gg$ entry at zero, which vanishes for both polynomials. Uniqueness in the polynomial-growth class follows by stopping the harmonic difference. Hence $\tau=3n-2/3$ and $\operatorname{Var}T=10n-17/18$. The zero-response obstruction concerns a lower bound, not the actual size of the variance.

## 7. Comparison to a waiting-time baseline

For context, strict positivity alone is elementary. The hazard of crossing conditional on survival is bounded above by $\Lambda=\|\sum_{w_k>0}A_k\|$. The survival function $s(t)$ is absolutely continuous with $-s'(t)\le\Lambda s(t)$ by the live jump rates. Thus $l(t)=-\log s(t)$ is continuous, nondecreasing and $\Lambda$-Lipschitz, starting at zero and tending to infinity. Its lower generalized inverse at a rate-one exponential $E_1$ has the law of $T$. Differences of inverse values at two positive arguments dominate their separation divided by $\Lambda$. Squaring and averaging over independent copies yields $\operatorname{Var}T\ge 1/\Lambda^2$. One should also take the maximum of (1) and $1/(\Lambda^2 t_+^2)$.

The projection in (5) matters beyond a separate floor. For $h>0$ and $v>\alpha+h^2$, the numerator of (1) exceeds both $\alpha$ and $[\sqrt v-h]_+^2$. The gain over the latter is $2h(\sqrt v-\sqrt{v-\alpha})$. In Section 6 the entropy bound (1) with the resolved test and $Q$ omitted gives approximately $0.0241744$ at $n=8$ against an actual $0.1452041$, well above the hazard baseline for the bound. At $n=1$ the hazard baseline is stronger. These conservative bounds need not be close to the exact answer.

The theorem concerns an entropy inequality with computable corrections. It neither requires nor implies an uncorrected quantum TUR. See the [comparisons and scope](../review.md).
