# The leakage profile of the open Néel forward chain and its two endpoint laws

Denis Titov · Independent researcher · 20 December 2026 UTC

## 1. Answer to the proposal

[Qingyun Qian's proposal #4132](https://github.com/OpenRSI-Foundation/physics-commons/issues/4132) asks for the thermodynamic one-step squared residual per site. Take the even open chain of length $L=2M$ with unit PXP flips, no adjacent excitations, and alternating root $1010\cdots10$. Let $B_n$ be the matrix of allowed flips that increase Hamming distance from $n$ to $n+1$. Let $f_n$ be the normalized result of $n$ forward steps from the root. Then $f_n=v_n$, $\beta_n=\|B_nf_n\|$ and the residual in the proposal is $r_n=B_n^\dagger f_{n+1}-\beta_n f_n$.

**Interior theorem.** For every sequence with $n/L\to\nu\in(0,1)$, in particular $n=\lfloor\nu L\rfloor$,
$$
 \ell(\nu)=\lim_{L\to\infty}\frac{\|r_n\|^2}{L}
   =\frac{u\,s^2}{2}\ \in (0,\infty).
 \tag{1}
$$
Equations (4)–(6) give a convergent expression using only the specified $\nu$. This covers all three questions about existence, value and sign. Sections 2–4 adapt the open-chain argument from [Theorem 1 of my submission #4260](https://github.com/DTitovAI/physics-commons-research/blob/563d525fde30008ce2590d627c0d23825837d576/pc-352-bulk-leakage/proof.md#1-statements). I attribute (1) to that submission.

**Additional theorem.** The limiting curve has different orders of vanishing at its two ends. Define $C=\sum_{p\ge1}(\sum_{m\ge1}(2m+1)^{-2p})^2$. Then
$$
 \lim_{\nu\downarrow0}\frac{\ell(\nu)}{\nu^3}=\frac49,\qquad
 \lim_{\nu\uparrow1}\frac{\ell(\nu)}{1-\nu}=4C.
 \tag{2}
$$
In particular the curve extends continuously by zero. Sections 5–7 give a quantitative lower bound and prove (2). The order of limits matters. We first fix $\nu$ and let $L$ tend to infinity. These statements leave open simultaneous edge scaling with $L$ and the real-time revival question in [B24](https://openquantumproblems.com/p/B24).

## 2. One additional move

Label the initially occupied sites by $A_i$ and the next, empty sites by $C_i$. Write a configuration as a set of completed moves. $A_i$ deletes its excitation and $C_i$ creates one, requiring $A_i,A_{i+1}$ first. At the open right end $C_M$ needs only $A_M$. Every ideal in this order is a legal configuration, and conversely. All are reachable in their Hamming layer.

Let $a_X$ be the probability that a uniform ordering of the moves in $X$ respects the constraints. Writing $H_+=\sum_n B_n$ in block form, these are the coefficients of $H_+^n f_0/n!$ on layer $n$. Put
$$
 Z_{M,n}=\sum_{|X|=n}a_X^2,\qquad
 \mu_n(X)=a_X^2/Z_{M,n},\qquad
 R(X)=\sum_{Y:X\to Y} a_Y/a_X .
$$
Here the arrows are legal single additions. Then $(B_n^\dagger B_n f_n)(X)=(n+1)R(X) f_n(X)$, since the sum of predecessor coefficients at $Y$ is $(n+1)a_Y$. The forward image at $Y$ is $(n+1)a_Y/\sqrt{Z_{M,n}}$, so $(B_n^\dagger f_{n+1})(X)=\sqrt{Z_{M,n}/Z_{M,n+1}} R(X)f_n(X)$. Removing its orthogonal projection onto $f_n$ gives
$$
 \|B_n^\dagger f_{n+1}-\|B_nf_n\| f_n\|^2
 =\frac{Z_{M,n}}{Z_{M,n+1}}\operatorname{Var}_{\mu_n} R .
 \tag{3}
$$

The one-step error is the one studied in [Turner et al., Appendix B](https://arxiv.org/abs/1806.10933). We use the path weights of [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263), deriving the formulas we need. Read the chain in two-site cells. Split at each missing $C$ bond. A possible final block with $C_M$ present is treated in §4. An ordinary tile is either a vacancy $0$ (one undeleted $A$), or a connected path $p\ge1$ of deleted $A$ sites with all $p-1$ intervening $C$ moves made. Write $(l_i,k_i,b_i)$ for length in cells, moves and probability. They are $(1,0,1)$ at $0$ and $(p,2p-1,b_p)$ on a path. Probabilities multiply across components. For independent uniform move times, conditional on deletion times $1-s_i$, each internal bond contributes $\min(s_i,s_{i+1})$. Thus
$$
 b_p=\langle 1,K^{p-1}1\rangle=2\sum_{m\ge0}\lambda_m^p,\qquad
 K(s,t)=\min(s,t),\quad \lambda_m=\frac4{\pi^2(2m+1)^2}.
$$
Indeed the kernel inverts $-d^2/ds^2$ with zero value at zero and zero derivative at one. The orthonormal half-integer sine basis has squared integrals $2\lambda_m$. In particular $b_1=1,b_2=1/3$ and $b_p=2\lambda_0^p(1+O(9^{-p}))$, uniformly by summing the tail relative to its first term.

Assign a reward to an ordered neighboring pair
$$
 g(i,j)=
 \begin{cases}
 1&i=0,\\
 0&i>0,\ j=0,\\
 b_{i+j}/(b_i b_j)&i,j>0 .
 \end{cases}
$$
The first case adds a deletion. In the last case a bond merges two paths. Away from the terminal tile, $R$ adds these rewards over successive tiles. All insertion ratios are at most one by restriction of orders.

## 3. A computable variance at fixed density

Given $\eta=2\nu$, choose $u>0$ and $\rho>0$ so that
$$
 w_i=b_i^2\rho^{l_i}u^{k_i},\qquad
 \sum w_i=1,\qquad E k=\eta E l .
 \tag{4}
$$
Here $E$ uses independent tile indices $I,J,K'$ with law $w$. For any fixed $u$, the first sum increases from zero to infinity as $\rho$ increases to $(\lambda_0^2 u^2)^{-1}$. All moments converge exponentially at its root. Write $x=\log u$, $\psi(x)=-\log\rho$. Implicit differentiation gives $\psi'=Ek/El$ and $\psi''=E(k-\psi'l)^2/El>0$. As $u\downarrow0$ the vacancy dominates. For $u\to\infty$ every fixed tile weight vanishes by the radius bound, so $El\to\infty$ and $Ek/El\to2$ since $2l-k\le2$. This proves existence, uniqueness and continuity for all interior densities.

Define
$$
 m=E g(I,J)/E l,\quad V_i=k_i-\eta l_i,\quad
 Y_{ij}=g(i,j)-m l_i,\qquad
 \mathcal V(F)=E F_{IJ}^2+2E F_{IJ} F_{JK'}
 \tag{5}
$$
for centered real pair scores $F$. The answer uses
$$
 s^2=\frac{1}{E l}\min_{\gamma\in\mathbb R}
           \mathcal V\big(Y_{ij}-\gamma V_i\big).
 \tag{6}
$$
All sums are absolutely convergent. To see strict positivity, decompose a centered score into its two conditional means $a(i),b(j)$ and the remaining doubly centered $h(i,j)$. Orthogonality and independence give
$\mathcal V(F)=E(a(I)+b(I))^2+E h(I,J)^2$.
The mixed difference on indices $0,1$ equals
$g(0,0)-g(0,1)-g(1,0)+g(1,1)=1/3$, also for every score in (6). Thus $h$ cannot vanish. The coefficient of $\gamma^2$ is $E V^2>0$, and the minimum is strictly positive.

## 4. Coefficient extraction and boundary effects

Here is a derivation including the conditioning on the exact shell. Temporarily put $w_i(z,x)=b_i^2 z^{l_i}\exp(x k_i)$ and
$$
 (T v)_i=\sum_j w_j(z,x)e^{t g(i,j)} v_j .
$$
This acts analytically on bounded sequences near $|z|\le\rho$ at real $x$ and $t=0$, also for small complex perturbations. Uniform exponential tails of the weights and bounded rewards justify termwise differentiation. Use $W v=\sum_i w_i v_i$. We construct a generating function whose coefficient of $z^M e^{nx}$ is the sum of $a_X^2 e^{tR(X)}$ in the bulk.

For open ends there may be one special terminal tile $p\ge1$ with the last bond $C_M$ present. Its probability $d_p=\langle 1,K^{p-1}s\rangle$ includes the extra factor $s$ on the final site, so $0<d_p\le b_p$. Write $D_p=d_p^2 z^p e^{2px}$. An ordinary final tile has reward $e_0=1$ or $e_i=d_i/b_i$ for $i>0$. Immediately before a special tile the reward is $j_{0p}=1$ or $j_{ip}=d_{i+p}/(b_i d_p)$ for $i>0$. A special final tile contributes no further reward. All these ratios are bounded by one. Thus
$$
 G_{\rm op}=1+\sum_p D_p+W(I-T)^{-1}v,\qquad
 v(i)=e^{t e_i}+\sum_{p\ge1}D_p e^{t j_{ip}} .
$$
This includes the empty word and a lone special tile. The expression follows by geometric series for small $z$. In particular, each term $WT^k v$ has exactly $k+1$ ordinary tiles. The last factor sums the alternatives of no terminal block and one special block. Together these disjoint cases count every open string once.

At $t=0$, $T=\mathbf1 W$ has rank one. The pole near $z=\rho$ is simple and continues as $z=e^{-\psi(x,t)}$, with $\psi(x,0)=\psi(x)$. In detail set $U=T-\mathbf1 W$. Then $\|U\|=O(|t|)$, and the inverse reduces by the rank-one formula to $(I-U)^{-1}$ and the scalar denominator $1-W(I-U)^{-1}\mathbf1$. Its derivative in $z$ is nonzero at the root. The coefficient of $(1-z e^{\psi(x,t)})^{-1}$ is analytic and strictly positive for real parameters close to $t=0$. At zero this follows directly from the displayed formulas and the positive derivative of $\sum w_i$.

For the second coefficient take $x+i\theta$ with real $x$. At $t=0$ a singularity with $|z|\le\rho$ requires all phases $l_i\arg z+k_i\theta$ to be zero modulo $2\pi$. The vacancy and single deletion force both phases to be zero separately. Hence away from any small angular neighborhood of zero there is a uniform larger disk of analyticity. Near zero, after subtracting the simple pole there is likewise a larger disk for the remainder. Indeed at the positive point the zero is isolated and simple, and on the remaining compact part the denominator is separated from zero. Both properties persist for sufficiently small real $t$ including the corresponding small real change of $x$. The larger radii can be taken relative to the new positive radius. This also gives uniformity for densities in compact interior intervals by a finite cover.

Let $\eta_M=n/M$ and choose the real saddle $x(t)$ by $\psi_x(x(t),t)=\eta_M$. The positive second derivative at zero gives an analytic saddle for small $t$. With $A$ the pole coefficient just described and $F(t)=\psi(x(t),t)-\eta_M x(t)$, the weighted shell sum is
$$
 \sum_{|X|=n}a_X^2 e^{tR(X)}
 =\frac{A(x(t),t)\exp(M F(t))}
        {\sqrt{2\pi M\psi_{xx}(x(t),t)}}(1+o(1)).
 \tag{7}
$$
Indeed Cauchy extraction of $z^M$ leaves the pole contribution with exponentially small remainder near zero, and the angular complement is exponentially smaller. In Fourier extraction of the move count the local exponent relative to its central value is
$M(-\psi_{xx}\theta^2/2+O(|\theta|^3))$ by the saddle condition. Its real part is at most $-c M\theta^2$ on a sufficiently small arc, so rescaling by $\sqrt M$ gives (7) by Gaussian integration. All errors are uniform for the indicated parameters.

To identify the derivatives of $F$, take a line $(x+\epsilon a,\epsilon b)$ through the solution at $t=0$, and write $\lambda,\xi$ for the first two derivatives of $\psi$ along it. At the continued pole $T$ has eigenvalue one and an analytic right eigenvector $v$ with $E v=1$ under the fixed initial law. For example, normalize $(I-U)^{-1}\mathbf1$. Differentiating $Tv=v$ at zero, the first derivative of the kernel is its original value times
$D_{ij}=a k_j+b g(i,j)-\lambda l_j$.
Averaging gives $E D_{IJ}=0$, hence $\lambda=a\eta_M+b m$ with (4)–(5) at $\eta_M$. Also $v'_i=E_J D_{iJ}$. Differentiating twice and averaging now gives
$$
 \xi E l=E D_{IJ}^2+2 E D_{IJ}D_{JK'} .
$$
Replacing the single-tile terms indexed by $j$ with the same terms indexed by $i$ preserves the last expression, by the conditional-mean decomposition in §3. Since $F'(0)=m$ and $F''(0)=\psi_{tt}-\psi_{xt}^2/\psi_{xx}$, minimizing this directional second derivative at $b=1$ over $a$ gives exactly (6).

Taking the ratio of (7) at $t=h/\sqrt M$ and zero proves convergence of the moment generating functions of $(R-Mm)/\sqrt M$ to $\exp(h^2s^2/2)$ for each fixed real $h$, with $m$ evaluated at $\eta_M$. This argument uses real $t$ only and avoids differentiating the error term in (7). It proves the Gaussian limit and convergence of second moments (bounds at opposite nonzero $h$ give uniform exponential tails). In particular $\operatorname{Var}R/M\to s^2$. At $t=0$, increasing $n$ by one changes the leading exponent by $-x(0)+o(1)$ since $\partial_\eta F(0)=-x(0)$. Thus $Z_{M,n}/Z_{M,n+1}\to u$. With $L=2M$, equation (3) proves (1).

## 5. A quantitative bound at every interior density

Write $D=E l$, $\rho=w_0$, $S=1-\rho$ and $W_i=\mathbf 1_{\{i=0\}}$. In particular $k_i=2l_i-1-W_i$, so
$$
 d=2(1-\nu)=(1+\rho)/D,\qquad V_i=d l_i-1-W_i.
$$
For any centered score $F$ set $M(F)=\min_\gamma \mathcal V(F-\gamma V_i)$. With $V_i$ centered, independence gives
$$
 M(F)=\mathcal V(F)-
 \frac{\big(E[F_{IJ}(V_I+V_J)]\big)^2}{E V_I^2}.
 \tag{8}
$$
In the adjacent product $(F_{IJ}-\gamma V_I)(F_{JK'}-\gamma V_J)$, independence eliminates the terms $E[V_I F_{JK'}]$ and $E[V_I V_J]$. The remaining linear term contributes $-2\gamma E[F_{IJ}V_J]$ to (5). Also $M(Y+aV_i)=M(Y)$ for any scalar $a$, and $\ell=uM(Y)/(2D)$.

The path weights $b_p$ are log-convex for $p\ge1$ by Cauchy–Schwarz on the positive power sum in §2. Thus $b_{i+j}/(b_i b_j)$ is nondecreasing in each positive integer index. Its minimum there is $b_2/b_1^2=1/3$.

Let $Z_i=\mathbf 1_{\{i>0\}}-S$. For every $\gamma$ the product $Z_I Z_J$ is orthogonal to all one-tile terms of $Y-\gamma V$. The contribution from $I=0$ in $g$ depends on $I$ alone. Consequently
$$
 E[g(I,J) Z_I Z_J]=\rho^2 E[g(I,J)\mathbf 1_{\{I,J>0\}}]
 \ \ge\ \rho^2 S^2/3 .
$$
Only the doubly centered part $h$ in §3 contributes to this inner product. Since $E[(Z_I Z_J)^2]=\rho^2 S^2$, Cauchy–Schwarz gives
$$
 M(Y)\ge \rho^2 S^2/9,\qquad
 \ell(\nu)\ge \frac{u\,\rho^2(1-\rho)^2}{18D}.
 \tag{9}
$$

## 6. The dilute limit

As $u\downarrow0$, the weights of paths with $p\ge2$ sum to $O(u^3)$, also when multiplied by any fixed power of $p$. This follows from $w_p\le u^{2p-1}$ for $u<1$. Hence $D=1+O(u^3)$, $S=u+O(u^2)$, $w_1=\rho u$ and $2\nu=u+O(u^2)$. The lower bound in (9) has leading term $u^2/9$ for $M(Y)$.

For the upper bound take $F=Y+V_i=T_{ij}-(E T/D)l_i$ where $T_{ij}=g(i,j)+k_i-l_i$. On the indices $\{0,1\}^2$ the sole nonzero value of $T$ is $T_{11}=1/3$. All other pairs have at least one path of length at least two, and $|T_{ij}|\le 1+l_i$. Therefore
$$
 E T=O(u^2),\qquad E T^2=w_1^2/9+O(u^3),\qquad
 E[T_{IJ}T_{JK'}]=O(u^3).
$$
For the last assertion the only contributing triple using just the first two indices is $(1,1,1)$. The other contributions obey the same bound by the path moment estimate. Centering by $(E T/D)l_i$ changes the quadratic expression by $O(u^3)$ by Cauchy–Schwarz. Hence $M(Y)\le\mathcal V(F)=u^2/9+O(u^3)$. Together with (9) this gives $\ell=u^3/18+O(u^4)$, proving the first limit in (2).

## 7. The dense limit

Write $\lambda=\lambda_0=4/\pi^2$, $q=\lambda^2\rho u^2$ and $c_p=b_p/\lambda^p$ for $p\ge1$. Section 2 gives
$$
 c_p=2\sum_{m\ge0}(2m+1)^{-2p}=2+O(9^{-p}),\qquad
 w_p=c_p^2 q^p/u .
$$
As $u\to\infty$, $\rho=O(u^{-2})$ because $q<1$. Summing the geometric main term gives $u(1-\rho)=4q/(1-q)+O(1)$, so $1-q\sim4/u$. The first two length moments follow by summing $p q^p$ and $p^2 q^p$. In particular
$$
 D\sim u/4,\qquad E l^2\sim u^2/8,\qquad
 1-\nu\sim2/u,\qquad E V^2\longrightarrow1.
$$
The last relation uses $V=d l-1-W$ and $E(l W)=\rho$.

Set $a_0=0$ and $a_p=1/c_p-1/2=O(9^{-p})$ for $p>0$. For $i,j>0$,
$$
 g(i,j)=\frac{c_{i+j}}{c_i c_j}
 =\frac12+a_i+a_j+O(9^{-i-j}).
$$
The error has $L^2(w\otimes w)$ norm $O(u^{-1})$ since $\sum_{p\ge1}w_p9^{-2p}=O(u^{-1})$. Extending the estimate in norm to all indices costs $O(\sqrt\rho)=O(u^{-1})$. Further, $E|a_I|=O(u^{-1})$, and
$$
 u E a_I^2=\sum_{p\ge1}q^p(1-c_p/2)^2\ \longrightarrow\ C>0
$$
by dominated convergence. This proves convergence of the series defining $C$ as well.

Take $F=Y+V_i/2$. Its exact form is
$$
 F_{ij}=g(i,j)-\tfrac12-\tfrac12 W_i
 -\big(Eg-(1+\rho)/2\big)l_i/D .
$$
The coefficient of $l_i/D$ is $O(u^{-1})$ and $l_i/D$ is bounded in $L^2$. With $A_i=a_i-Ea_I$ we thus have $F_{ij}=A_i+A_j+B_{ij}$ with $\|B\|_2=O(u^{-1})$. Since $\|A\|_2=O(u^{-1/2})$, Cauchy–Schwarz in (5) gives
$$
 \mathcal V(F)=4\operatorname{Var}(a_I)+O(u^{-3/2})=4C/u+o(u^{-1}).
$$
Here the common middle index in consecutive pairs contributes half the leading variance. Finally $E[A_I V_I]=O(u^{-1})$ by the exponential decay of $a_p$ and $|V_p|\le 2p+2$ for positive $p$. The remainder contributes $O(u^{-1})$ to $E[F_{IJ}(V_I+V_J)]$ by Cauchy–Schwarz. Thus the subtraction in (8) has order at most $u^{-2}$, and $M(Y)=4C/u+o(u^{-1})$. Substituting in $\ell=u M(Y)/(2D)$ gives $\ell\sim8C/u\sim4C(1-\nu)$ as claimed.
