# Natural-scale separation for every exponential Green-energy minimizer

**PC-12331.** Fix a connected compact Riemann surface with smooth positive probability area $\sigma$, a fixed exponent $\beta>0$ and a smooth Riemannian distance $d$. For the normalized logarithmic Green potential of the question, **every global minimizing $N$-tuple** for $\int_X\exp(\beta\sum_j G(z,w_j))\,d\sigma(z)$, with repetitions allowed in the optimization, satisfies
$$\min_{i\ne j} d(w_i,w_j)\ge c N^{-1/2},\qquad N\ge2.$$

This addresses [Hedenmalm and Xie, Problem 7.1.6](https://arxiv.org/abs/2610.15004). Their Theorem 7.1.5 excludes exact collisions for fixed $N$. Their [companion construction](https://arxiv.org/abs/2610.14990) gives separated configurations without asserting that every minimizer has that property. Sections 1–5 are a common argument with the covering result for PC-12332, reproduced here for completeness. Sections 6–7 derive a quadratic small-value estimate and uniform separation without assuming a covering bound.

## 1. A variational inequality valid in each divisor class

Write $p=\beta>0$ throughout. On the compact connected Riemann surface $X$ take the conformal metric $g$ with area form the given smooth positive probability measure $\sigma$. Any fixed smooth Riemannian metric is uniformly equivalent to $g$. Use
$$g_N=Ng,\quad d_N=\sqrt N\, d_g,\quad d\mu=N\,d\sigma,\quad B_r(x)=B_{d_N}(x,r).$$
We use the Laplacian with Euclidean expression $\partial_x^2+\partial_y^2$ in a flat chart. The Green kernel has logarithmic singularity, total background $\sigma$ and zero $\sigma$-mean. Thus the distributional Laplacian of a sum of $N$ such potentials, as a measure, is $2\pi$ times the counting measure minus $2\pi N\sigma$.

A minimizing tuple exists by compactness and continuity of the energy (the kernel is bounded above and its exponential extends continuously through the diagonal). Let $D$ be its effective divisor including multiplicities, $V_D$ its potential sum, and $L=\mathcal O(D)$. Give its canonical section $s_0$ norm $\exp V_D$. This gives a smooth Hermitian metric on $L$, since the logarithmic singularities cancel against the local factors of the section. Equivalently the local defining functions of $D$ are the components of $s_0$, their ratios define the line bundle, and division of $\exp V_D$ by the modulus of each local defining function gives the smooth frame norm. Write $s$ for the constant rescaling with
$$\int_X |s|^p\,d\sigma=1,\qquad M=\max_X |s|\ge1.$$

For any nonzero holomorphic section $f$ of $L$, its zero divisor has degree $N$ and $\log|f|$ minus its $\sigma$-mean is the Green potential of that divisor, by the distributional Laplacian and uniqueness up to constants. Hence the minimality of $D$ gives
$$p\int_X\log\frac{|f|}{|s|}\,d\sigma
 \le \log\int_X |f|^p\,d\sigma.$$
Using $\log u\le u-1$ and multiplying by $N$ yields
$$p\int_X\log\frac{|f|}{|s|}\,d\mu
\le\int_X (|f|^p-|s|^p)\,d\mu. \tag{1}$$
We require only variations *within* this bundle. All such sections give admissible competitors because repetitions are allowed. Constants below can depend on $X,\sigma,p$. They are uniform for every such bundle and all sufficiently large $N$.

## 2. Local estimates with the scaled metric

Here are details of the uniformity used in the proof. On fixed coordinate charts with $g=\rho_0|dz|^2$ a local holomorphic frame can be taken to have norm $\exp(-N\phi)$ with $\Delta_{\rm flat}\phi=2\pi\rho_0$. Indeed solve this scalar Poisson equation once on a slightly larger disk. The difference of the actual log frame norm and $-N\phi$ is harmonic and can be absorbed by a nowhere zero holomorphic factor. On recentering, remove the harmonic part of the Taylor polynomial through degree two in the same way. In centered coordinates,
$$\phi(z)=\tfrac{\pi}{2}\rho_0(0)|z|^2+O(|z|^3).$$
By compactness the upper and lower quadratic bounds on a small fixed disk are uniform. In $\zeta=\sqrt N z$, fixed-radius balls have uniformly comparable Euclidean geometry and frame norms bounded above and below by positive constants depending only on the fixed radius. In particular, for a holomorphic section $h$ on $B_2(y)$,
$$\sup_{B_1(y)}|h|^p\le C_p\int_{B_2(y)} |h|^p\,d\mu. \tag{2}$$
This follows from the submean inequality for the $p$-th power of a holomorphic modulus in a chart. Cauchy estimates also bound the first and second derivatives of its component on smaller disks by the supremum on the larger disk.

The volumes of $B_r$ are at most $C r^2$ for all $r>0$ and at least $c r^2$ for $r\le c_0\sqrt N$, by compactness and scaling. A maximal $1/2$-separated set therefore covers by unit balls, has bounded overlap for balls of any fixed radius and has at most $C(1+j)^2$ centers in a shell $j\le d_N(x,\cdot)<j+1$. We use this nonsharp counting bound also for subsets of such nets.

### A uniform correction estimate

For a smooth $L$-valued $(0,1)$-form $h$ supported in $B_1(y)$ there is a solution $\bar\partial u=h$ with
$$\int_X |u(z)|^2 e^{2b d_N(y,z)}\,d\mu(z)\le C\int_X |h|^2\,d\mu \tag{3}$$
for some fixed $b>0$. The unweighted version holds for arbitrary smooth $h$. Form norms here use $g_N$.

For clarity we prove this estimate. Locally put $\rho=N\rho_0$, write the squared frame norm as $e^{-\psi}$ and a compactly supported form as $v=a\,d\bar z$ in the frame. With $l=a/\rho$ and $\chi=\psi-\log\rho$, the adjoint has component $-2\rho^{-1}(\partial_z-\psi_z)a$. Integration by parts gives
$$\begin{aligned}
\|\bar\partial^*v\|_2^2
&=4\int |(\partial_z-\chi_z)l|^2 e^{-\chi}\,dx\,dy\\
&=4\int \big(|\partial_{\bar z}l|^2+\chi_{z\bar z}|l|^2\big)e^{-\chi}\,dx\,dy,\\
\|v\|_2^2&=2\int |l|^2\rho e^{-\chi}\,dx\,dy .
\end{aligned}$$
The second line follows by commuting $\partial_{\bar z}$ past $\partial_z-\chi_z$. Here $\chi_{z\bar z}=\pi\rho-(\log\rho_0)_{z\bar z}\ge c\rho$ for large $N$. Apply this bound to the products of $v$ with a fixed finite smooth partition whose squares sum to one. Derivatives of the partition have $g_N$-norm $O(N^{-1/2})$. The product rule and the triangle inequality in the sum of squared norms give $\|\bar\partial^*v\|_2\ge c_1\|v\|_2$ globally for large $N$.

For $w=b d_N(y,\cdot)$ the operator $T=e^w\bar\partial e^{-w}$ differs from $\bar\partial$ by multiplication by $-\bar\partial w$ of norm $O(b)$. The adjoint bound persists with $c_1/2$ for small $b$. The Lipschitz weight is bounded for each $N$ and the product rule applies weakly. The functional on $T^*v$ defined by pairing $v$ with $e^wh$ has norm at most $2\|e^wh\|_2/c_1$. Extend it and use Hilbert space duality to solve $TU=e^wh$ with the corresponding norm bound. Then $u=e^{-w}U$ gives (3), since $w\le b$ on the support of $h$. Smoothness follows locally by subtracting a Cauchy integral of the smooth right hand side. Use $w=0$ for the global unweighted estimate.

Two consequences will be useful.

* If $|h|\le A$ and $h$ has the support in (3), the solution can be taken with $|u(z)|\le CA e^{-b d_N(y,z)}$. Outside $B_3(y)$ use (2) with power two and (3). Near the support, in fixed-size scaled charts subtract a local Cauchy transform of the component of $h$ restricted to a disk. Its supremum is $O(A)$ since $1/|\zeta|$ is locally integrable. The remainder is holomorphic on the interior and (2) or its disk version bounds it by $O(A)$ on a smaller disk.
* At each $y$ there is a global holomorphic section $P_y$ with
$$|P_y|\ge c>0\text{ on }B_1(y),\qquad |P_y(z)|\le C e^{-b d_N(y,z)}. \tag{4}$$
Indeed cut off the centered local frame on a fixed **unscaled** disk, leaving it unchanged on a smaller disk. The $\bar\partial$ error is supported where $\phi$ is uniformly positive. Its scaled $L^2$ norm is $O(e^{-c_2 N})$ after decreasing $c_2$. Subtract the unweighted solution. On the inner disk away from its boundary the correction is holomorphic and exponentially small by (2). The frame itself has Gaussian decay there and is bounded below on $B_1(y)$. Outside a still smaller fixed disk the resulting holomorphic section has exponentially small local $L^2$ norm by the two bounds, hence exponentially small supremum by (2). Since $\operatorname{diam}_{d_N}X=O(\sqrt N)$ this gives (4), decreasing $b$ if needed.

## 3. Phase variation and the initial estimate at small values

Write $\langle\cdot\rangle$ for uniform circular averaging in $\theta$ and $m=\min(p,2)$. For complex numbers $u,v$,
$$0\le \left\langle |u+e^{i\theta}v|^p-|u|^p\right\rangle
\le C_p |v|^m (|u|+|v|)^{p-m}. \tag{5}$$
The lower bound is subharmonicity. For $p\le2$ apply concavity to the squared modulus and use subadditivity at power $p/2$. For $p>2$ Taylor's inequality gives (5) because the linear term averages to zero.

Apply (1) to $f=s+e^{i\theta}tP_y$, using the circular mean of the log modulus, $\log\max(|s|,t|P_y|)$. The positive part of $\log|f|$ is bounded for fixed $N,t$ and the circular mean is bounded below by $\log|s|$, an integrable function. This justifies interchange of integrals, even if a single phase yields an identically zero section. By (4), (5) and polynomial volume growth, for any fixed $T$ and $0<t\le T$,
$$p\int_X \log^+\frac{t|P_y|}{|s|}\,d\mu\le C_T t^m M^{p-m}.$$
Choose $t=2v/c$ with $c$ from (4), and $T=2/c$. Then for every $y$ and $0<v\le1$,
$$\mu\{z\in B_1(y): |s(z)|\le v\}\le C M^{p-m}v^m . \tag{6}$$

## 4. Removing a peak at controlled cost

Fix $x$ with $|s(x)|=M$, put $r(z)=d_N(x,z)$ and $A_R=\int_{B_R(x)}|s|^p\,d\mu$. By (2) at the center (or its smaller disk version) and the volume bound,
$$cM^p\le A_R\le C R^2 M^p\qquad (R\ge 5).$$
For $5\le R\le R_0$ take a smooth radial cutoff $0\le\xi\le1$ equal to one up to $R$, zero from $R+1$ on, with bounded scaled derivative. The upper limit $R_0$ will be a fixed constant chosen below. We take $N$ large enough for $R_0+4$ to be below the scaled injectivity radius.

Solve $\bar\partial u=s\bar\partial\xi$ by splitting the form with a smooth nonnegative partition of unity on unit balls with separated centers $y_i$ within distance two of the sphere of radius $R$. With $a_i=\sup_{B_1(y_i)}|s|$, the pointwise consequence of (3) gives
$$|u(z)|\le C\sum_i a_i e^{-b d_N(z,y_i)}.$$
Taking powers yields
$$|u(z)|^p\le C_p\sum_i a_i^p e^{-b\min(p,1)d_N(z,y_i)}.$$
Indeed use subadditivity for $p\le1$ and weighted Hölder with the uniformly summable exponential weights for $p>1$. Fix $0<\lambda<b\min(p,1)/2$, $\alpha=\lambda/(1+p)$, and put
$$D_R=\int_X e^{-\alpha|r-R|}|s|^p\,d\mu.$$
As $|r(z)-R|\le 2+d_N(z,y_i)$, integration, (2) and bounded overlap on $|r-R|\le4$ give
$$\int_X e^{\lambda|r-R|}|u|^p\,d\mu\le C\sum_i a_i^p\le C' D_R. \tag{7}$$
For $p>1$ Hölder with these weights gives $\int |s|^{p-1}|u|\,d\mu\le C D_R$, since $\lambda/(p-1)\ge\alpha$. The constants here are independent of $R_0,R,N$.

Given $\eta>0$, one can choose $R_0$ depending only on the fixed data and $\eta$ such that some $R\in[5,R_0]$ has $D_R\le\eta A_R$. In fact, for $0<\delta<\alpha/2$,
$$\begin{aligned}
\int_5^\infty e^{-\delta R}D_R\,dR
&\le C_\alpha\int_X e^{-\delta\max(5,r)} |s|^p\,d\mu\\
&= C_\alpha\delta\int_5^\infty e^{-\delta R}A_R\,dR .
\end{aligned}$$
For the inequality split the inner integral at $r$ if $r>5$, integrating two exponentials. The equality is Fubini. First fix $\delta$ with $2C_\alpha\delta<\eta$. Then take $R_0$ large enough that the integral involving $A_R$ up to $R_0$ accounts for at least half its total, uniformly by the quadratic upper and constant lower bounds after division by $M^p$. This proves the choice of radius. Only the scalar integrals use arbitrarily large radii.

Set $h=\xi s-u$ (holomorphic), $a=1/2+e^{i\theta}/4$ and $f=s-ah$. The multiplier $1-a\xi$ has modulus at most one everywhere and at most $3/4$ on $B_R(x)$. The error $au$ costs at most $C D_R$ in the integrated $p$-th power by (7), using subadditivity for $p\le1$ and the bound $C_p(|s|^{p-1}|u|+|u|^p)$ for the increase when $p>1$. Thus, choosing $\eta$ sufficiently small **before** fixing $R_0$, we have for every phase
$$\int_X(|f|^p-|s|^p)\,d\mu
\le -[1-(3/4)^p]A_R+C D_R\le -c_3 M^p. \tag{8}$$

## 5. The logarithmic cost and a uniform maximum

At every point with $s\ne0$ the circular mean of $\log(|f|/|s|)$ is
$$\log\max\left(\left|1-\frac{h}{2s}\right|,\frac{|h|}{4|s|}\right)
\ \ge\ -C\min(1,|h|/|s|). \tag{9}$$
The maximum is at least $1/3$ by the triangle inequality, and for $|h/s|\le1$ use the first term. The same integrability justification as in §3 applies with the lower bound $\log|s|-\log 3$ for the mean of $\log|f|$.

The construction and the now fixed $R_0$ give $|h(z)|\le C_{R_0} M e^{-b r(z)}$, by the estimate for $u$ and the bounded number of centers. Cover the shell $j\le r<j+1$ by at most $C(1+j)^2$ unit balls. In the shell the part with $|s|\le e^{-bj/2}$ has measure at most $C(1+j)^2 M^{p-m} e^{-bmj/2}$ by (6). On the complement $|h|/|s|\le C_{R_0}M e^{-bj/2}$. Combining with the trivial bound one, the integral of the minimum in (9) is at most
$$C\sum_{j\ge0}(1+j)^2 \min\{1,C'(M^{p-m}+M)e^{-c_4 j}\}
\le C''(1+\log M)^3.$$
For the last bound split the series at a sufficiently large constant times $1+\log M$ and sum the exponential tail. Averaging (1) and using (8) and (9) yields
$$c_3 M^p\le C_p(1+\log M)^3.$$
For fixed $p>0$ this forces a uniform bound on $M$. In particular for all sufficiently large $N$ every minimizer satisfies
$$\sup_X |s|\le C,\qquad
\mu\{z\in B_1(y): |s(z)|\le v\}\le C v^{\min(p,2)}\quad(0<v\le1). \tag{10}$$

## 6. Raising the small-value exponent to two

We show that, for every fixed $p>0$,
$$\mu\{z\in B_1(y): |s(z)|\le v\}\le C v^2 \qquad (0<v\le1) \tag{11}$$
uniformly in the center, the minimizer and all sufficiently large $N$. For $p\ge2$ this is (10).

Let $0<p<2$. Suppose we have the bound in (11) with power $\gamma$ instead of two, starting at $\gamma=p$ by (10). For $0\le q<\gamma$ it follows that
$$\sup_y\int_{B_1(y)} |s|^{-q}\,d\mu\le C_q.$$
The part with $|s|>1$ is bounded by volume. On $2^{-j-1}<|s|\le 2^{-j}$ sum $C2^{(j+1)q-j\gamma}$ for $j\ge0$. The zero set is finite.

For every $p\le l\le2$ and $u\ne0$ the phase average in (5) is bounded above by
$$C_p |v|^l |u|^{p-l}. \tag{12}$$
For $|v|\le |u|/2$, Taylor expansion off the origin bounds the average by $C_p |v|^2 |u|^{p-2}$, which suffices. For $|v|>|u|/2$ use $C_p |v|^p$ and $l\ge p$.

Take $l=\min(2,\gamma+p/2)$, so $0\le l-p<\gamma$. By the negative moment bound, (4) and a unit-ball covering in shells,
$$\int_X |P_y|^l |s|^{p-l}\,d\mu
 \le C\sum_{j\ge0}(1+j)^2 e^{-blj}<\infty$$
with a uniform bound. Apply (1) again to $s+e^{i\theta}tP_y$ with (12) in place of (5). The integrated upper bound is now $C t^l$. As in §3 this proves the sublevel estimate with exponent $l$. Each step short of the last increases the exponent by $p/2$. It reaches two in finitely many steps for fixed $p$, never using a negative moment at the endpoint of its integrability range. This proves (11).

## 7. From sublevels to separation including repeated entries

Fix a zero and use the centered scaled coordinate and frame of §2. Let $F(\zeta)$ be the holomorphic component of $s$ and $a=|F'(0)|$. In a uniform small disk contained in the scaled unit ball, $F(0)=0$ and (10) plus Cauchy's estimate give
$$|F(\zeta)-F'(0)\zeta|\le K|\zeta|^2,\qquad a\le K,$$
with uniform $K$. On the disk $|\zeta|\le r$, the section norm is at most $C(a r+Kr^2)$, while the measure is at least $c r^2$. For small $r$ the displayed norm bound is at most one. By (11),
$$c r^2\le C'(a r+Kr^2)^2.$$
Divide by $r^2$ and send $r$ to zero. We obtain $a\ge c_1>0$, in particular simplicity. The same Taylor estimate shows that $F$ cannot vanish at a second point with $0<|\zeta|<c_1/(2K)$ within this disk. Uniform chart comparison therefore gives a strictly positive minimum separation in $d_N$, as claimed for large $N$.

For each remaining fixed $N\ge2$, [Hedenmalm and Xie, Theorem 7.1.5](https://arxiv.org/abs/2610.15004) applies to this same functional with any fixed positive exponent, and excludes collisions at a local minimum. In particular there are none on the compact set of global minimizers in $X^N$. The minimum pair distance is continuous there and has a strictly positive minimum. Taking the smaller constant over these finitely many degrees, undoing the scaling and using equivalence of smooth metrics proves the claim. There is no assertion of uniformity as $p$ decreases to zero.
