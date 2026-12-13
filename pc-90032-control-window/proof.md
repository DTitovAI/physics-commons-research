# The transition window for one-sided control

## 1. Claim and scope

Use the unit interval, speed $+1$ and the inlet control of [PC-90032](https://github.com/OpenRSI-Foundation/physics-commons/issues/689). Write $C_\varepsilon(T)$ for its optimal worst-case cost from $L^2(0,1)$ to $L^2(0,T)$. Put $\delta=\varepsilon^{1/3}$ and define on $L^2(0,\infty)$

$$
 A(z)=12^{-1/3}\operatorname{Ai}(z/12^{1/3}),\qquad
 K_b(X,U)=A(b+X+U),\qquad k_b(U)=A(b+U).
$$

All operators below can be taken real. Write $\lambda_b=\|K_b\|^2$ and let $f_b$ be a real unit top eigenvector of $K_b^2$. Set $p_b=K_b f_b$, $d_b=p_b(0)^2$, $J_b=\int_0^\infty X p_b(X)p_b''(X)\,dX$. In particular $0<\lambda_b<1$ and $d_b>0$ as proved below.

**Theorem.** Uniformly for $b$ in any fixed compact real interval,

$$
 C_\varepsilon(2+\delta^2 b)^2
 =F(b)+\delta G(b)+O(\delta^2),
 \qquad F=\frac{\lambda_b}{1-\lambda_b},\qquad
 G=-\frac{(7/2+4F)d_b+2J_b}{1-\lambda_b}.
 \tag{1}
$$

The function $F$ decreases strictly from infinity to zero. At $b=0$ the limiting cost is exactly the expression proposed by [Maksim Krutikov, #719](https://github.com/OpenRSI-Foundation/physics-commons/issues/719), by a unitary change of scale. The correction is strictly negative there and throughout $b\ge0$. In particular for small positive viscosity the endpoint cost is strictly below its limit.

For a fixed allowed cost $c>0$, let $T_\varepsilon(c)=\inf\{T>0:C_\varepsilon(T)\le c\}$. With $b$ uniquely specified by $F(b)=c^2$,

$$
 T_\varepsilon(c)=2+\varepsilon^{2/3} b
 -\varepsilon\left(\frac72+\frac{\lambda_b}2+
            2(1-\lambda_b)\frac{J_b}{d_b}\right)
 +O_c(\varepsilon^{4/3}).
 \tag{2}
$$

This gives the width and position of the transition for every fixed budget. It also describes the first displacement at the budget $c=\sqrt{F(0)}$ where the term of order $\varepsilon^{2/3}$ vanishes.

## 2. An exact ratio without a limiting projection

We use the adjoint identity of [Koike and Laheurte, Proposition 2.1 and equations (14)–(17)](https://arxiv.org/pdf/2609.35355). It is equivalent to the Hilbert space duality obtained by integrating the controlled equation against the backward adjoint. The adjoint in forward time has generator $\partial_x+\varepsilon\partial_{xx}$ with zero boundary data. Its observation is $\varepsilon v_x(t,0)$. Thus the squared cost is the supremum of $\|v(T)\|^2$ divided by the squared observation norm on $[0,T]$. It suffices to take finite combinations of modes. For fixed $\varepsilon$, the sine expansion after undoing the exponential weight converges on $H^2\cap H^1_0$ in the Dirichlet graph norm, also after evolution uniformly in time. The weight and its inverse are bounded there for fixed viscosity, and the derivative trace is continuous there.

Set $\rho_n=1/(4\varepsilon)+\varepsilon n^2\pi^2$ and $e_n(t)=e^{-\rho_n t}$. Let $E_N$ send a vector of $N$ coefficients to the corresponding sum of these exponentials on the positive half-line. Its Gram matrix is $H_{ij}=1/(\rho_i+\rho_j)$. Define

$$
 D_{nn}=(-1)^{n+1}2\rho_n
        \prod_{j\le N,\ j\ne n}\frac{\rho_j+\rho_n}{|\rho_j-\rho_n|}.
$$

Then $DHD=H^{-1}$ by Cauchy inversion. For example the rational function $\prod_j(s-\rho_j)/(s+\rho_j)$ has residues $(-1)^N D_{jj}$ at $-\rho_j$. Its zeros give the off-diagonal identity in $HDH$, and differentiation at the zeros gives the diagonal entries $1/D_{jj}$ (the reciprocal relation also follows by reflection). Thus the map $h\mapsto E_N D E_N^* h$ is self-adjoint and its square is the orthogonal projection onto the range of $E_N$. It gives all boundary observations isometrically from that range.

Define the state operator $P_N$ by its kernel at $x\in(0,1),u>0$,

$$
 P_N(x,u)=e^{-x/(2\varepsilon)}\sum_{n=1}^N
 \frac{D_{nn}}{\varepsilon\pi n}\sin(n\pi x)e^{-\rho_n(T+u)} .
$$

The tail operator has kernel $Q_N(v,u)=\sum_n D_{nn}e^{-\rho_n(T+v+u)}$ for $v,u>0$. With input $h$, the state at $T$ is $P_N h$ and the unobserved trace after $T$ is $Q_Nh$. For the finite-dimensional cost one obtains

$$
 C_{\varepsilon,N}(T)^2=\sup_{\|h\|=1}
 \frac{\|P_N h\|^2}{1-\|Q_Nh\|^2}.
 \tag{3}
$$

Adding a component orthogonal to the range cannot increase this quotient, since both kernels kill it. In particular the supremum uses a **fixed** space. The denominator is positive by analyticity of nonzero finite sums and compactness of the finite-dimensional unit sphere.

Take $N\to\infty$ first, with $\varepsilon,T$ fixed. The sine and hyperbolic sine products give, as in Koike–Laheurte Lemma 5.2,

$$
 \frac{D_{nn}}{\varepsilon\pi n}\longrightarrow
 2(-1)^{n+1}\frac{\pi n}{\omega_n}\sinh\omega_n,
 \qquad \omega_n=\sqrt{\pi^2n^2+1/(2\varepsilon^2)} .
$$

Each magnitude increases to its limit. At $t\ge T$ the Gaussian in $n$ dominates any of the resulting polynomial factors times $e^{\omega_n}$, including after one spatial derivative. Integrating in the half-line variables costs only powers of $1/\rho_n$. Consequently $P_N,Q_N$ converge in Hilbert–Schmidt norm to kernels $P,Q$. Wherever $\|Q\|<1$, (3) passes to the limit uniformly on the unit sphere, with left side increasing to the full cost squared. We will verify this condition in the window. This argument uses no interchange of a supremum with pointwise convergence of a family of projections.
## 3. The inlet layer and the moving time

Write $P(x,u)=L(T+u,x)$, $Q(v,u)=\varepsilon L_x(T+v+u,0)$. Put $q(r)=(1/2+r^2)^{1/2}$ positive on the real axis. By odd extension in the frequency index and Poisson summation with spacing $\pi\varepsilon$,

$$
 L(t,x)=\frac{1}{2\pi i\varepsilon}\sum_{j\in\mathbb Z}
 \int_{\mathbb R}\frac r{q(r)}
 \left(e^{q(r)/\varepsilon}-e^{-q(r)/\varepsilon}\right)
 e^{[-t(r^2+1/4)-x/2+ir(1-x+2j)]/\varepsilon}\,dr .
 \tag{4}
$$

Indeed $(-1)^{n+1}\sin(n\pi x)=\sin(n\pi(1-x))$. The unshifted summand is Schwartz at fixed $t,\varepsilon>0$. This formula and its derivative at $x=0$ can also be obtained by first summing a finite number of images and passing to the limit with the following geometric bounds.

Dilate each positive time or space variable unitarily by $\delta^2$, so the new kernels acquire the factor $\delta^2$. Extend the state output by zero for $X>\delta^{-2}$. In (4) write $x=\delta^2 X$, $t=2+\delta^2 v$, with $v\ge-B$ for fixed $B$. Reflect $r$ to $-r$ for $j<0$ and shift the contour to $r=ia+\delta w=i/2+\delta p$, where $a=1/2-\delta$ and $p=w-i$, $w\in\mathbb R$. The integrand is analytic in the intervening strip, and horizontal tails vanish by Gaussian decay. Define the direct positive-exponential term
$$
 H_\delta(X,v)=\frac1{2\pi}\int_{\mathbb R}
 \frac{r}{i q(r)}\exp\left\{\frac{q(r)-t(r^2+1/4)+ir}{\delta^3}-ipX\right\}dw .
$$
The paired image $j=-1$ contributes $-e^{-X/\delta}H_\delta(-X,v)$. Each subsequent pair has the same two integrands multiplied by $e^{2imr/\varepsilon}$ with $m=1,2,\ldots$. Terms from the negative exponential acquire $-e^{-2q(r)/\varepsilon}$.

Here are uniform estimates for these operations. With $q_0=(1/2-a^2)^{1/2}$ one has
$$
 q_0\le\Re q(r)\le q_0+\delta^2 w^2/(4q_0^3).
$$
In fact $(\Re q)^2=q_0^2+\delta^2w^2+a^2\delta^2 w^2/(\Re q)^2$. The ratio $r/q$ is uniformly bounded. The value $q_0-2(1/4-a^2)-a$ is $O(\delta^3)$, $(1/4-a^2)/\delta=1-\delta$, and $2-1/(4q_0^3)=12\delta+O(\delta^2)$. For small $\delta$ the modulus of the direct integrand, also after up to two $X$ derivatives, is at most
$$
 C_B e^{-X-c v_+-c w^2},\qquad v_+=\max(v,0)
$$
for some $c>0$, even when $X<0$. Reflected factors at $X\ge0$ use $e^{-X/\delta+X}\le e^{-X}$. This proves exponential smallness of all discarded images and signs in Hilbert–Schmidt norm. In the derivative for $Q$ the differentiation is $\delta\partial_X$, including differentiation of the inlet layer.

For $|\delta p|$ small the Taylor series at $r=i/2$ gives
$$
 q=1/2+i\delta p+2\delta^2p^2-4i\delta^3p^3-12\delta^4p^4+O(\delta^5|p|^5),
 \qquad r/(i q)=1-4i\delta p+O(\delta^2|p|^2).
$$
Thus the exponent is $-4ip^3-i(v+X)p+\delta(-12p^4-vp^2)+O(\delta^2|p|^5)$. Use the [Airy contour integral](https://dlmf.nist.gov/9.5) in the form
$$
 A(z)=\frac1{2\pi}\int_{\mathbb R-i} e^{-i(4p^3+zp)}\,dp .
$$
The deformation follows by closing the two tails in the decay sectors, or by moving the real oscillatory integral down a unit, with vertical ends of size $O(R^{-2})$. Since $12A''=zA$, the correction $4A'-12 A^{(4)}+vA''$ equals $2A'-X A''$. We obtain
$$
 H_\delta(X,v)=A(v+X)+\delta[2A'(v+X)-X A''(v+X)]
       +O_B(\delta^2 e^{-X-c v_+}).
 \tag{5}
$$
The remainder has the same bound after one $X$ derivative. For precision, expand the exponential by linear interpolation of its exponent between the cubic and the exact value. The quadratic error is at most half the squared exponent difference times the larger endpoint modulus. On $|\delta p|\le\eta$ with fixed small $\eta$, this gives $\delta^2$ times a polynomial in $|p|,|v|$ against the preceding Gaussian estimate with a possibly smaller $c$. The complement is exponentially small in $1/\delta^2$ for both integrands. In this argument the spatial factor is exact, so the estimate is uniform even for negative $X$.

Writing $U,V$ for the dilated time variables, the two scaled kernels are therefore, up to exponentially small errors,
$$
 \begin{aligned}
 P(X,U)&=H_\delta(X,b+U)-e^{-X/\delta}H_\delta(-X,b+U),\\
 Q(V,U)&=(H_\delta+2\delta\partial_X H_\delta)(0,b+U+V).
 \end{aligned}
 \tag{6}
$$
We reuse the operator names under dilation. Extending the right side of the first line beyond $\delta^{-2}$ changes its norm by an exponentially small amount as well. In particular the reflected term has norm of order $\sqrt{\delta}$ and cannot simply be dropped in a first-order calculation.
## 4. The two Gram operators

Suppress $b$ in $K,k$. Write $M=K^2$, $B_1(X,U)=2A'(b+X+U)-X A''(b+X+U)$. In operator norm, uniformly on compact sets of $b$,
$$
 \begin{aligned}
 P^*P&=M+\delta(K B_1+B_1^*K-\tfrac32 k\otimes k)+O_B(\delta^2),\\
 Q^*Q&=M-4\delta\, k\otimes k+O_B(\delta^2).
 \end{aligned}
 \tag{7}
$$
Indeed $Q=K+4\delta\,\partial_b K+O_B(\delta^2)$ in Hilbert–Schmidt norm by (5)–(6). Integration of a total derivative in the common variable gives $M'=-k\otimes k$. For $P$, the direct term has expansion $K+\delta B_1+O_B(\delta^2)$ in the same norm. At fixed $X\ge0$ the two rows $H_\delta(\pm X,b+\cdot)$ have $L^2$ norms bounded by $C e^X$ and differ from $k$ by at most $C(\delta+X)e^X$, by (5) and the derivative bound. Therefore in each cross product with one or two image factors, replacing both rows by $k$ costs
$$
 O_B\left(\int_0^\infty e^{-X/\delta}(\delta+X)e^{2X}\,dX\right)=O_B(\delta^2).
$$
The remaining rank-one coefficients sum to $-2\delta+\delta/2$. This accounts for the difference between the two lines of (7).

## 5. Spectral facts for the limiting operator

The full-line transform with kernel $A(X+U)$ is a unitary involution by Fourier transformation (reflection followed by a multiplier of modulus one). For the Fourier identity one may use the preceding real oscillatory integral on compactly supported smooth tests and then Plancherel. The operator $K_b$ is its restriction from positive input to output in $[b,\infty)$ after translation. It is nonzero and compact by the Airy integral estimates. The full output of any positive-half-line input is analytic in its spatial argument, by the shifted contour bound on every compact complex set and Cauchy–Schwarz. If the norm were one a maximizing unit vector would give an output vanishing on $(-\infty,b)$, impossible by analyticity and unitarity. As $b\to-\infty$ the norm tends to one by testing any fixed compactly supported unit vector on the positive half-line. As $b\to+\infty$ even the Hilbert–Schmidt norm tends to zero by exponential decay.

The commuting operator and simplicity are classical, see [Tracy and Widom, in particular Lemma 1](https://arxiv.org/pdf/hep-th/9211141). We include an argument in the present normalization for simplicity and strict motion of each positive eigenvalue. Let
$$
 \mathcal L_b=-\partial_X(X\partial_X)+ X(X+b)/12 .
$$
Applying this expression in either variable of $K_b$ gives the same function by the Airy equation. Thus $K_b$ and $M_b$ commute with it on smooth, exponentially decreasing functions with the same property for their derivatives. Boundary terms vanish at zero because of the factor $X$. Every positive eigenspace of $M_b$ consists of such functions, analytic at zero, by the kernel equation. On this finite space $\mathcal L_b$ is symmetric and preserves the space. For each of its eigenvalues the analytic Taylor recurrence fixes a solution from its value at zero (the next coefficient has multiplier $-(n+1)^2$). Hence its eigenvalues within this space are distinct. A real orthonormal eigenbasis $f_i$ there also diagonalizes $K_b$, and $\langle k_b,f_i\rangle=(K_b f_i)(0)\ne0$.

Differentiate $[\mathcal L_b,M_b]=0$ on fixed test vectors at this $b$. The operations are allowed by the contour estimates with every fixed derivative. Between two such basis vectors of the same $M_b$ eigenvalue the commutator with $\mathcal L'_b$ has zero matrix element. The remaining term gives
$$
 (\mu_i-\mu_j)\langle f_i,k_b\rangle\langle k_b,f_j\rangle=0
$$
where $\mu_i$ are the eigenvalues of $\mathcal L_b$. Hence the space is one-dimensional. In particular the top eigenvalue of $M_b$ is simple. Local smooth dependence follows, for instance, by integrating the resolvent on a small isolating circle and normalizing the projected vector. Thus $\lambda_b'=-d_b<0$, and both the spectral gap and $1-\lambda_b$ have positive minima on compact $b$ intervals. In particular (7) gives $\|Q\|<1$ there for small $\delta$.
## 6. Maximization and inversion

For unit input $h$, put $m=\langle M_b h,h\rangle$. The zeroth-order quotient $m/(1-m)$ has a deficit from $F(b)$ bounded below by a positive constant times the squared distance from $h$ to the top unit eigenvectors, by the gap. The first-order coefficient in (3) is uniformly Lipschitz on the unit sphere, and the remainder is uniformly $O_B(\delta^2)$ by (7). Maximizing a linear error in the distance times $\delta$ against the quadratic deficit costs only $O_B(\delta^2)$. Thus evaluation at $f_b$ suffices through first order. In that direction $B_1 f_b=2p_b'-X p_b''$, so the numerator correction is
$$
 4\int_0^\infty p_b p_b'\,dX-2J_b-\tfrac32d_b
       =-\tfrac72 d_b-2J_b .
$$
The correction to $\|Q f_b\|^2$ is $-4d_b$. These yield (1). For $b\ge0$ the Airy function is positive on all arguments in the kernel, so the top vector can be taken nonnegative by maximizing the quadratic form of the positive kernel $M_b$. Then $p_b>0$ and $p_b''(X)>0$ for $X>0$ by the Airy equation. Hence $J_b>0$ in this range.

Finally, extending a successful control by zero shows that the cost is nonincreasing in time. We have $F'=-d_b/(1-\lambda_b)^2<0$. The values of the scaled time parameter $b-\delta G(b)/F'(b)\pm C\delta^2$ bracket the budget crossing for a fixed sufficiently large $C$, by (1) and smoothness. Substituting $G$ proves (2), without needing strict monotonicity in time at fixed viscosity.

**Scope.** This concerns a linear scalar equation, one inlet and fixed positive budgets. The remainder is uniform on compact sets of the scaled time. It does not assert uniformity for budgets tending to zero or infinity. The endpoint limit is credited to [the earlier candidate proof](https://github.com/maxkrut/physics-commons-pc-90032/blob/ee70b8502bbc569479943a6cc4d2bcae5e908c95/submission/proof.md). The additional conclusions are the uniform moving window, its first correction with the inlet-layer contribution and the inverse budget law.
