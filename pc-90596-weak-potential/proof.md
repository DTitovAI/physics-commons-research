# Weak periodic potentials, the long-time gap and finite observation times

Denis Titov · [PC-90596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90596)

## 1. Results

Use the time unit $m/\gamma$, the velocity unit $\sqrt{T/m}$ and the length unit $\sqrt{mT}/\gamma$. Write $f$ for the dimensionless drive and use the resulting circle of fixed length $\ell$. Set the potential divided by temperature equal to $\epsilon U(x)$ with $U$ fixed, smooth, real, periodic and nonconstant. Thus

$$
dx=v\,dt,\qquad dv=(f-v+\epsilon F(x))\,dt+\sqrt2\,dW,\qquad F=-U'.
$$

Use the lift for $X_t=\int_0^t v_s\,ds$. Write $j=\mathbb E v$ in stationarity, $D=\lim_{t\to\infty}\mathrm{Var}(X_t)/(2t)$ and $h(t)=t-1+e^{-t}$. By stationarity, $\mathbb E[v\,g'(x)]=0$ for every smooth periodic $g$. Thus a weight with nonzero current can be normalized to spatial mean one. Write it as $w=1+g'$ and $Y_t=X_t+g(x_t)-g(x_0)$. This has the same limiting diffusivity. The bound in the question amounts to

$$
G_w(t)=\tfrac12\mathrm{Var}(Y_t)-h(t)j/f\ \ge0
$$

when $j/f>0$, since $Q_1=f\,\mathrm{Var}(Y_t)/(tj)$. We extend $j/f$ by continuity at equilibrium only for the proof.

**Theorem.** Fix $0<M<\infty$. For all sufficiently small $0<|\epsilon|$ and all $0<|f|\le M$ we have the following conclusions.

* There is $c>0$ independent of $\epsilon,f$ with $D-j/f\ge c\epsilon^2 f^2$. This proves the long-time comparison in this range for every weight.
* For unit weight there are $f_*>0$ and $0<t_-<t_+<\infty$ independent of $\epsilon,f$ such that $G_1(t)>0$ if $0<|f|\le f_*$ **at every time** $t>0$, or if $t\le t_-$ or $t\ge t_+$ **throughout the drive range**.
* For each fixed smooth nonconstant normalized weight there is a sufficiently small potential interval on which $G_w(t)>0$ for every $t>0$ throughout the drive range. The interval may depend on $w$.

All constants can depend on $U,\ell,M$. These are perturbative results. The unrestricted problem, including general potential strengths, remains open. In particular the third conclusion does not pass to the unit weight by a uniform limit.

## 2. Uniform response estimates

We include details because expanding at fixed time alone would leave a gap at diverging observation times. All analytic extensions below use the bilinear moment formulas, without conjugation of the variables being continued.

Let $P_t$ denote the kinetic transition operator. Near the compact segment $\epsilon=0$, $|f|\le M$, the invariant functional $\pi$ and stationary mean are locally analytic in the two parameters. For any fixed smooth observable $A=w(x)v$ its stationary autocovariance $C_A(s)$ and its derivatives of any fixed finite order decay exponentially in $s$, locally uniformly. Here is a proof.

Work on measurable functions with norm $\sup |u(x,v)|e^{-a|v|}$ for a fixed $a>0$, also using the space with $2a$. At a real free reference point the time-one kernel has a simple eigenvalue one with exponentially decaying complementary powers. Indeed the terminal velocity from $v$ is Gaussian of mean $f+(v-f)e^{-s}$ and variance $1-e^{-2s}$. Conditional on that velocity, the integrated position noise has variance

$$
2\int_0^s(1-e^{-r})^2\,dr-\frac{(1-e^{-s})^4}{1-e^{-2s}}
=2s+O(1).
$$

After wrapping, all nonconstant Fourier modes thus sum in absolute value to $O(e^{-c s})$ uniformly in the conditional mean for large $s$. The remaining velocity Gaussian differs from the invariant Gaussian in weighted total variation by at most
$C e^{-s}(1+|v|)\exp(a e^{-s}|v|)$ for $s\ge1$, by differentiating the density in mean and variance. Division by the initial weight $e^{a|v|}$ gives the claimed operator bound, also with $2a$.

For $0\le s\le1$, perturb the drift by $b(x)=\delta f+\epsilon F(x)$. In the free expectation the multiplier is

$$
\exp\left\{\frac1{\sqrt2}\int_0^s b(x_r)\,dW_r-\frac14\int_0^s b(x_r)^2\,dr\right\}.
$$

This gives the real transition by Girsanov and an analytic extension in operator norm. Indeed the two stochastic integrals for $1,F$ have uniformly bounded exponential moments of all fixed orders by bounded quadratic variation. Cauchy–Schwarz with the terminal Gaussian exponential moment bounds the weighted expectation uniformly in initial state after division by its weight. The same argument bounds the Taylor series on smaller parameter disks. This also gives uniform analytic bounds for $P_s A$.

For clarity, take disjoint contours about one and about the remaining spectrum of $P_1$, the latter inside a circle of radius strictly below one. The resolvent remains bounded on them by its Neumann series. The first spectral projection still has rank one by norm continuity and fixes constants. The contour integral for the complementary powers gives exponential decay. Since $P_s$ commutes with $P_1$ and fixes constants, this gives $P_s=\Pi+O(e^{-cs})$ for all $s$, with $\Pi u=\pi(u)1$. For real parameters the limiting functional is the unique probability law, by weighted total variation convergence from each point. The two weighted spaces give consistent limits. Cauchy estimates give exponential bounds for parameter derivatives on smaller disks. A finite cover suffices for the compact segment. Finally, multiplication by $A$ maps the first space into the second, proving the covariance assertion from $\pi(A(P_s-\Pi)A)$.

It follows that

$$
D=\int_0^\infty C_A(s)\,ds,\qquad
\tfrac12\mathrm{Var}(Y_t)=\int_0^t(t-s) C_A(s)\,ds .
$$

The bounded endpoint term changes the variance by at most $O(\sqrt t+1)$, proving independence of $D$ from $w$. Set $B=D-j/f$. Then

$$
G_w(t)=tB+L_w(t),\quad
L_w(t)=(1-e^{-t})j/f-\int_0^\infty\min(s,t)C_A(s)\,ds . \tag{1}
$$

Thus $L_w$ and its parameter derivatives are bounded and have uniform limits as $t\to\infty$. For $t\le1$, $G_w(t)/t^2$ has bounded derivatives and extends continuously to $t=0$ with value $(C_A(0)-j/f)/2$. Continuity follows from continuous paths and uniform moments, with parameter derivatives by local analytic bounds. The quotient $j/f$ is analytic since $j=0$ at $f=0$ by the Gibbs law. It stays positive near the free segment since there it equals one.

One more consequence will be useful. Starting from a fixed law $\nu$ of finite exponential moments, the derivatives of the mean displacement per time and the half-variance per time converge to those of $j,D$. For the covariance at $s,s+u$ replace $\pi$ in
$\pi(A(P_u-\Pi)A)$ by $\nu P_s$, and subtract $(\nu P_s A)(\nu P_s(P_u-\Pi)A)$. The difference from stationarity is $O(e^{-c(s+u)})$, including derivatives, so its integral is bounded. The mean follows directly from mixing. Similarly, for a fixed observation time, sending a preparation interval of length $R$ to infinity gives stationary moments with all the indicated derivatives. Here the initial law may also vary analytically with parameters.

## 3. Double vanishing in the drive

For fixed small $\epsilon$, start in the zero-drive Gibbs law proportional to $\exp(-v^2/2-\epsilon U(x))$. Subscript $f$ in this section keeps that same initial law. Then
$\mathbb E_f e^{-fX_t}=1$. Indeed, relative to equilibrium the path density is

$$
\exp\{(f/2)(v_t-v_0+X_t-\epsilon\int_0^t F(x_s)\,ds)-f^2t/4\}.
$$

Equilibrium path reversal with velocity flip preserves its law, fixes $v_t-v_0$ and the integral of $F$, and negates $X_t$. Invariance follows also by integration by parts in the Gibbs density, since the Hamiltonian part of the generator is skew and changes sign under velocity flip, while the OU part is symmetric. The reversed density integrates to one.

Put $a_t(f)=\mathbb E_f X_t$ and $b_t(f)=\mathrm{Var}_f X_t/2$. At fixed $t$ the cumulant expansion gives

$$
0=-f a_t(f)+f^2 b_t(f)+O_t(f^4)
$$

since the equilibrium third cumulant vanishes by reversal. These derivatives exist by the path density and Gaussian tails at fixed time. Thus $a_t'(0)=b_t(0)$ and $a_t''(0)/2=b_t'(0)$. Divide by $t$ and use Section 2. Hence $B$ vanishes to order at least two in $f$, even when $U$ is asymmetric.

## 4. Second variation for one Fourier mode

Throughout, a second coefficient means the coefficient of $\epsilon^2$, i.e. half the second derivative at zero. Use $k\in(2\pi/\ell)\mathbb Z\setminus\{0\}$ and $F(x)=\sum F_k e^{ikx}$. In the free stationary process $v=f+\eta$ with $\mathbb E\eta_s\eta_r=e^{-|s-r|}$ and the position has an independent uniform phase. Define

$$
r(u)=e^{-k^2 h(u)},\quad \omega=k f,\quad
R(u)=r(u)\cos(\omega u),\quad C(\omega)=\int_0^\infty R(u)\,du .
$$

The dependence on $k$ is implicit. All per-mode formulas below are summed over **both** signs with weight $|F_k|^2$. The sign pair takes the real part.

Start the dynamics at time $-R_0$ with the free law, holding that law fixed in $\epsilon$. For each finite preparation time one may differentiate the integral equations pathwise, by bounded derivatives of $F$. Write $x^0$ for the free lift. In the expansion $v=v^0+\epsilon v^{(1)}+\epsilon^2v^{(2)}+\cdots$,

$$
v^{(1)}_s=\int_{-R_0}^s e^{-(s-p)}F(x^0_p)\,dp,\qquad
v^{(2)}_s=\int_{-R_0}^s e^{-(s-p)}F'(x^0_p)
\int_{-R_0}^p h'(p-q)F(x^0_q)\,dq\,dp .
$$

In the expectations used below one can send $R_0\to\infty$ after averaging over the phase. Only opposite modes pair. The factor $r(p-q)$ then supplies integrable decay, also with any fixed polynomial lag factor. The exponential filters are integrable, and smoothness makes the Fourier sums absolutely convergent even with the displayed powers of $k$. Since $|k|\ge 2\pi/\ell$, a common tail bound is available. Section 2 identifies the limits with the stationary coefficients. No infinite-past derivative of the position itself is required.

The linear mean and unit-weight variance coefficients vanish by uniform phase. Per mode the second coefficient of $j$ is
$-k\int_0^\infty h'(u)r(u)\sin(\omega u)\,du=-f C(\omega)$ by $r'=-k^2 h'r$. In particular the second coefficient of $j/f$ is $-C(\omega)$, also at zero by continuity.

For the displacement let

$$
K_t(z)=\frac12\int_0^t\int_0^t e^{-|s-y-z|}\,ds\,dy,\quad
H=K_t(0)=h(t),\quad
W_t(u)=\int_0^u\int_0^\infty e^{-a}K_t(z+a)\,da\,dz .
$$

Write $X^{(i)}=\int_0^t v^{(i)}_s\,ds$. The second coefficient of $\mathrm{Var}(X_t)/2$ is $\mathrm{Var}(X^{(1)})/2+\mathrm{Cov}(X^0,X^{(2)})$. Per mode the first term is $\int_0^\infty R(u)K_t(u)\,du$. Indeed the difference of two independent unit exponential lags has density $e^{-|a|}/2$, and the covariance of the unfiltered forces is $R$ per mode.

For the cross term put $p=s-a$, $q=p-u$. Gaussian integration gives

$$
\mathbb E\left[(X^0-ft)e^{ik(x_p^0-x_q^0)}\right]
=ik\,r(u)e^{i\omega u}\int_0^t\int_0^u e^{-|s-a-z-y|}\,dz\,dy .
$$

Multiplication by $ik$ from $F'$ and integration in $a,s,u$ gives $-2k^2\int_0^\infty R(u)h'(u)W_t(u)\,du$. In particular the outside causal filter in $W_t$ remains present. The resulting second coefficient of $G_1(t)$ per mode is

$$
A_k(t,f)=\int_0^\infty R(u)
\left[H+K_t(u)-2k^2h'(u)W_t(u)\right]du . \tag{2}
$$

## 5. Strict long-time slope

We have $0\le K_t(z)\le H\le t$ and $K_t(z)/t\to1$ for fixed $z$, hence $W_t(u)/t\to u$ with upper bound $u$. Dominated convergence in (2), followed by integration by parts, gives the per-mode second coefficient of $B$,

$$
\lim_{t\to\infty} A_k(t,f)/t
=2\int_0^\infty (r(u)+ur'(u))\cos(\omega u)\,du
=-2\omega C'(\omega). \tag{3}
$$

For strict positivity, $r(u)$ is a positive mixture of Gaussians in $u$. Here are details. With $y>0$,

$$
\frac{d}{dy}h(\sqrt y)=\tfrac12\int_0^1 e^{-b\sqrt y}\,db.
$$

For $b>0$, the exponential is the Laplace transform of
$b e^{-b^2/(4s)}/(2\sqrt\pi s^{3/2})$ on $s>0$, by the Gaussian integral. Thus $k^2 h(\sqrt y)=\int(1-e^{-sy})\,d\nu(s)$ with $\int s\,d\nu=k^2/2$. Take independent Poisson jumps of sizes $s$ with intensity $\nu$ on each dyadic size interval. The sum $S$ of all jumps is almost surely finite by its finite expectation. Multiplying the elementary Poisson transforms and taking limits gives $r(u)=\mathbb E e^{-Su^2}$. There is no atom at zero since $r(u)\to0$. Integrating in $u$ first gives

$$
C(\omega)=\mathbb E\left[\frac{\sqrt\pi}{2\sqrt S}e^{-\omega^2/(4S)}\right].
$$

The moments needed to differentiate are finite by integrating $u^m r(u)$ for $m=0,2$. Hence $-\omega C'(\omega)>0$ for every $\omega\ne0$, and $-C''(0)>0$.

To see rigorously why higher terms cannot swamp (3) at tiny drive, $B$ is divisible analytically by $\epsilon^2$ from Section 4 and by $f^2$ from Section 3. At their intersection the Taylor series is divisible by the product. The value of $B/(\epsilon^2 f^2)$ on the free segment is therefore

$$
\sum_{k\ne0}|F_k|^2 \frac{-2 k f C'(k f)}{f^2},
$$

with terms $-2k^2 C''(0)$ inside the weighted sum at $f=0$. Uniform domination follows from $|C'(\omega)|\le|\omega|\int u^2r(u)\,du$ and smoothness of $F$. Since $F\ne0$ the sum is strictly positive and continuous on a compact interval. This proves the first conclusion.

## 6. Uniform control of time endpoints

First use $w=1$. The free and linear coefficients of $G_1$ vanish. This also holds for $L_1$ in (1), so $L_1/\epsilon^2$ is bounded and continuous up to $t=\infty$, uniformly in the parameters, by the analytic bounds of Section 2. On bounded time intervals $G_1/(\epsilon^2 t^2)$ extends continuously to $t=0$ and $\epsilon=0$ as well.

At $f=0$ the kernel $K_t$ is even and strictly decreasing for $z>0$. In fact
$K_t(z)=(h(|z+t|)+h(|z-t|))/2-h(|z|)$
by the free increment variance. For $0<z<t$ its derivative is $e^{-t}\sinh z-1+e^{-z}<0$ (replace $t$ by $z$ for an upper bound), and for $z\ge t$ it is $-e^{-z}(\cosh t-1)$. Thus $W_t(u)\le\int_0^u K_t(z)\,dz$. At zero drive $r'\le0$, so integration by parts in (2) yields

$$
A_k(t,0)\ge\int_0^\infty r(u)[H-K_t(u)]\,du>0.
$$

For fixed $u$ the bracket tends to $h(u)$ as $t\to\infty$. Fatou's lemma on even a single nonzero mode, with all terms nonnegative, shows that $L_1/\epsilon^2$ at $\epsilon=f=0$, $t=\infty$ is strictly positive. Here $B$ vanishes at equilibrium, and (1) gives existence of the limit including the coefficient.

At $t=0$, stationarity of $v^2/2+\epsilon U$ gives $\mathbb E v^2=1+f j$. Thus

$$
\mathrm{Var}(v)-j/f=(1-j/f)(1+fj).
$$

The second coefficient of $G_1/t^2$ at zero time is
$(1+f^2)\sum_{k\ne0}|F_k|^2 C(k f)/2>0$.
By compactness this gives a uniform short-time interval for every drive in range.

By continuity at the equilibrium long-time corner there are $t_0<\infty$ and a joint neighborhood of $\epsilon=f=0$ with $L_1/\epsilon^2>0$ for all $t\ge t_0$. Since $B\ge0$, the bound holds there. Between the short interval and $t_0$ use compactness and the strict lower bound for $A_k(t,0)$, shrinking that neighborhood if necessary. This gives the all-time box. Finally for $f_*\le |f|\le M$, the term $tB$ dominates the uniformly bounded remainder in (1) after division by $\epsilon^2$ for all sufficiently large $t$.

For a fixed nonconstant weight take $g$ of zero spatial mean. At zero potential the uniform phase kills the covariance of $X_t$ with the endpoint term. Hence

$$
G_w(t)\big|_{\epsilon=0}
=\sum_{k\ne0}|g_k|^2(1-e^{-k^2 h(t)}\cos(kft)).
$$

This is strictly positive at every positive time. Its limit after division by $t^2$ at zero is $(1+f^2)\sum k^2|g_k|^2/2>0$. Its limit at infinity is $\sum |g_k|^2>0$, uniformly on the free segment. At infinity use continuity of $L_w$, which equals $G_w$ on this segment, and $B\ge0$. On the remaining compact intervals use the bounds of Section 2, dividing by $t^2$ near zero. This proves the last conclusion.

## 7. Boundary of the argument

The finite-time expression (2) retains a lag average. Replacing it with $\int_0^u K_t(z)\,dz$ gives the useful lower estimate at equilibrium. The cosine changes sign away from equilibrium, so this operation alone provides no such estimate there. The theorem gives no comparison for unrestricted amplitudes and no common potential radius over weights approaching a constant. The remaining regimes require additional information.
