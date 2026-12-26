# A shell-summation obstruction for vorticity in two dimensions

## 1. Statement

Use the torus, unforced equation and Biot–Savart normalization of [PC-9264](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9264). Write $B_{b,q}$ for the norm in that question. All constants may depend on $b,q$, the fixed torus and the Littlewood–Paley decomposition. Use normalized Haar measure and periods $2\pi$ for convenience.

**Theorem.** The proposed bound across all summation indices is false.

* For each fixed $b>0$ and each fixed $1\le q\le\infty$, $q\ne2$, there are smooth real mean-zero Euler solutions on $[0,1]$ with
$$
 \|\omega(0)\|_{B_{b,q}}=1,\qquad
 \|\omega\|_{L^\infty_t L^4_x}=1,\qquad
 \|\omega(1)\|_{B_{b,q}}\longrightarrow\infty .
$$
* For $q=2$ and $0<b\le1$, every solution as in the question, in its weakly continuous representative with initial trace $\omega_0$, satisfies, for $M=\|\omega\|_{L^\infty_tL^4_x}$,
$$
 \sup_{0\le t\le T}\|\omega(t)\|_{B_{b,2}}^2
 \le C_b\left(\|\omega_0\|_{B_{b,2}}^2+ M^2(TM)^{2b}\right).
$$

This gives precisely the good indices throughout the range $0<b\le1/2$ singled out in the question, and up to $b=1$. The squared logarithmic Fourier exponent is $\alpha=2b$. No claim is made for $b>1,q=2$, or that an individual smooth solution loses membership. The quantifier contradicted is a bound by the three stated inputs.

Write $P_j$ for the orthogonal projection to $2^j\le |k|<2^{j+1}$ for $j\ge1$ and include everything below 2 at $j=0$. The sharp-shell norm $N$ and the given norm satisfy
$$
 c N(f)\le\|f\|_{B_{b,q}}\le C N(f).
$$
Indeed each piece is estimated by the sum of a bounded number of neighboring pieces of the other decomposition, by Plancherel, partition of unity and uniform multiplier bounds. The weights are comparable there. This also proves the assertion for either endpoint $q$. We will tune the **given** norm, not rely on a bound being locally bounded in its inputs. Changing the period just changes fixed frequency factors and the time-independent units of velocity. On the unit torus one can equivalently use integer Fourier labels and horizontal phases multiplied by $2\pi$.

## 2. A family of stationary backgrounds

Fix $m$, to be sent to infinity last. Set $S_i=16^i$ for $1\le i\le m$. We construct a smooth horizontal shear $U=(V(y),0)$ of mean zero. On the $i$-th of $m$ disjoint small intervals $V'=S_i$. The vorticity $W$ of $U$ is $V'$ up to the fixed sign convention. In particular $U$ is the stipulated Biot–Savart velocity of $W$, and both are stationary.

We give details because the slopes must cost almost nothing in the input norms. Take a real smooth bump $h$ supported in $(-1,1)$, of integral zero and equal to one on a smaller interval. Write $h_\delta(y)=h((y-y_*)/\delta)$ about an interior point in a coordinate chart. For $0<s<1/4$,
$$
 \|h_\delta\|_4\lesssim \delta^{1/4},\qquad
 \|h_\delta\|_{H^s}\lesssim_s\delta^{1/2-s}.
$$
The second follows by interpolation of the elementary $L^2$ and $H^1$ bounds. Also $N(f)\lesssim_{b,s}\|f\|_{H^s}$ by exponential domination of any power of the shell index. Thus a sum of signed $S_i h_{\delta_i}$ on disjoint supports can give $W_*$ with the required slopes and
$\|W_*\|_4<1/4$, $\|W_*\|_{B_{b,q}}<1/16$. Choose one further disjoint bump $Z$ of the same shape divided by its $L^4$ norm. Then $\|Z\|_4=1$ and $\|Z\|_{B_{b,q}}<1/16$ by making it narrow, since $1/4-s>0$.

Use $W=W_*+\lambda Z$, $0\le\lambda\le1$. A mean-zero primitive with the appropriate sign gives $V$. All smooth norms for this family are bounded at fixed $m$, uniformly in $\lambda$. Choose real smooth $g_i(y)$ supported strictly inside the respective slope plateaus with $\|g_i\|_2=\sqrt2$.

## 3. The linear motion and exact normalization

Let $J$ be a large positive integer and $K=3\cdot 2^{J-1}$. Define
$$
 F_t=\sum_{i=1}^m g_i(y)\cos\big(K(x+h_i y-tV(y))\big),\qquad
 h_i=\begin{cases}0&q<2,\\ S_i&q>2.\end{cases}
$$
All phases define periodic waves, and $F_t$ solves transport by $U$. In particular $\|F_t\|_2=\sqrt m$ by disjointness and horizontal integration. At times 0 and 1 the $i$-th wave has, apart from its envelope, frequencies
$\pm(K,K(h_i-tS_i))$ since the local intercept of $V$ contributes only a constant phase. The horizontal frequencies are always $\pm K$.

Call an endpoint grouped if all slopes in these frequencies are zero and separated otherwise. The grouped shell is $J$. In the separated configuration packet $i$ has center in shell $J+4i$, since its radius there divided by $2^{J+4i}$ is $(3/2)\sqrt{1+16^{-2i}}$. In all cases the center is a fixed relative distance inside its shell.

For clarity, replacing each endpoint packet by its projection onto its designated shell costs $O_{m,b,L}(K^{-L})$ in $N$ and in $L^2$ for every fixed $L$. Its Fourier coefficients are translates of the rapidly decreasing one-dimensional coefficients of $g_i$, multiplied by phases and $1/2$. To leave the shell requires a vertical displacement of at least $cK$. Even the weighted sum of absolute coefficients there has the asserted bound, since each weight is at most a constant times $(1+\log(2+C_m K+|\text{displacement}|))^b$. This is uniform in the intercepts. Each designated separated projection thus has norm $1+o_m(1)$ in $L^2$, and the grouped projection has norm $\sqrt m+o_m(1)$ by the unprojected orthogonality. Here and below $o_m(1)$ tends to zero as $J\to\infty$ with $m$ fixed.

With $1/\infty=0$, write $(D_m,E_m)=(\sqrt m,m^{1/q})$ for $q<2$ and $(m^{1/q},\sqrt m)$ for $q>2$. Consequently
$$
 N(F_0)=J^b(D_m+o_m(1)),\qquad
 N(F_1)=J^b(E_m+o_m(1)).
$$
The second estimate holds even if restricted to the designated output shells.

Put $\varepsilon=aJ^{-b}/D_m$ for a real parameter $a$ in a fixed positive compact interval. Take initial vorticity $W+\varepsilon F_0$. Since $F_0$ is independent of $\lambda$ and $Z$ is disjoint from both initial terms other than itself, choosing
$$
 \lambda(a)=\left(1-\|W_*+\varepsilon F_0\|_4^4\right)^{1/4}
$$
gives norm exactly one. For fixed $m$ this is well-defined and continuous for all sufficiently large $J$, uniformly on the interval, because $b>0$ and $\|F_0\|_4\le C_m$. Take the interval endpoints $a_-=(8C)^{-1}$ and $a_+=4/c$, reducing $c$ or increasing $C$ if needed. The given logarithmic norm is below one at $a_-$ and above one at $a_+$ by the two norm comparisons, the triangle inequalities and $\|W\|_{B_{b,q}}<1/8$. Continuity gives equality for some $a$. All data have mean zero.

## 4. The active error

Use the classical global smooth two-dimensional periodic Euler solution from these data, so transport preserves the $L^4$ norm exactly. Let $v=u-U$. The velocity difference equation has advection by $u$, stretching term $v\cdot\nabla U$ and a pressure gradient. The mean-zero Biot–Savart convention gives the velocity equation since the curl residual vanishes and the spatial mean residual vanishes. Testing with $v$ yields
$$
 \sup_{0\le t\le1}\|v(t)\|_2
 \le e^{\|\nabla U\|_\infty}\|v(0)\|_2
 \le C_m\varepsilon/K.
$$
Only the initial inverse derivative uses horizontal frequency localization. No spectral support assumption on the evolving velocity is needed.

Now $e=\omega-W-\varepsilon F_t$ has zero initial data and solves
$$
 (\partial_t+u\cdot\nabla)e=-v\cdot\nabla(W+\varepsilon F_t).
$$
The gradient on the right is at most $C_m(1+\varepsilon K)$ in supremum norm, so
$$
 \|e(1)\|_2\le C_m\varepsilon (K^{-1}+\varepsilon)=o_m(\varepsilon).
$$
Project first to horizontal frequencies $\pm K$, removing $W$ exactly. This only decreases the sharp norm. Restricted to the at most $m$ designated output shells the weighted error is at most $C_{m,b}J^b\|e(1)\|_2$. Thus for all sufficiently large $J$ depending on $m$, the given final norm is at least
$$
 \tfrac12 c\,a_- E_m/D_m=\tfrac12 c\,a_- m^{|1/q-1/2|}.
$$
No estimate of the error over infinitely many shells in an $\ell^1$ norm was used. Even extremely fast growth of the constants with $m$ is harmless in this order of choices. This proves the negative assertion in both directions of summation mismatch.

## 5. The square sum

Here the point is to give a direct periodic argument with finite integrability. Denote by $\mathcal M$ the centered Hardy–Littlewood maximal operator on the torus. Write
$$
 D_j(f)=\int \fint_{|x-y|\le 2^{-j}}|f(x)-f(y)|^2\,dy\,dx,\qquad j\ge1 .
$$
Distances are geodesic. By Plancherel the multiplier of this quadratic form is comparable to $\min(1,2^{-2j}|k|^2)$. Indeed the average of $2(1-\cos(\xi\cdot z))$ on the unit ball has a positive quadratic leading term at zero, is positive away from zero and tends to 2 at infinity. Thus for $\gamma=2b>0$
$$
 \|f\|_{B_{b,2}}^2\asymp \|f\|_2^2+
 \sum_{j\ge1} j^{\gamma-1} D_j(f).
$$
For frequency $|k|\asymp2^l$, the sum up to $l$ has order $l^\gamma$ and the rest is geometrically bounded with the same upper bound.

First let the divergence-free drift $w$ be spatially smooth with integrable Lipschitz norm. Write $X_t$ for its volume-preserving flow, $f_t(X_t(a))=f_0(a)$. There is a nonnegative function
$$
 G(a)=C\int_0^T \mathcal M(|\nabla w(s)|)(X_s(a))\,ds,\qquad
 \|G\|_4\lesssim \int_0^T\|\nabla w(s)\|_4\,ds
$$
such that
$$
 d(a,a')\le d(X_t(a),X_t(a'))\exp(G(a)+G(a')).
$$
For the latter inequality use
$|w(x)-w(y)|\le C d(x,y)(\mathcal M|\nabla w|(x)+\mathcal M|\nabla w|(y))$.
This follows by telescoping the averages on balls of radii $2^{-h}d(x,y)$ about each endpoint using the $L^1$ Poincaré inequality, then comparing both largest averages on a common doubled ball. Large balls on the torus obey the same bounds with fixed constants. Integrate the resulting absolute log-distance derivative along the two trajectories. A shortest periodic displacement gives the derivative bound almost everywhere, including ties by the finite minimum rule. The norm bound uses the maximal theorem and volume preservation.

Fix $t$. Pull back the probability measure $dx\,\mathbf1_{d(x,y)\le 2^{-j}}dy/|B_{2^{-j}}|$ by $X_t$ in both coordinates. Its two marginals are uniform. Call a pair good if both $G$ values are at most $j\log(2)/4$, so its initial distance is at most $2^{-j/2}$. Split $f_0$ at $|k|\le 2^{j/8}$. On good pairs the low part changes by at most $C 2^{-j/4}\|f_0\|_2$ by Cauchy–Schwarz on the differentiated Fourier sum in dimension two. The squared high-part increment integrates to at most four times the squared high-tail norm by the marginals. The good contribution summed with weights $j^{\gamma-1}$ is bounded by $C_\gamma\|f_0\|_{B_{b,2}}^2$, since a frequency $k$ occurs in the tail only for $j<8\log_2 |k|$.

For bad pairs use symmetry to charge one bad endpoint $a$, then integrate the other endpoint over the **final** ball. The contribution to $D_j$ is bounded by
$$
 4\int_{\{G>j\log(2)/4\}}
 \big(|f_0(a)|^2+(\mathcal M|f_t|^2)(X_t(a))\big)\,da.
$$
Sum before estimating the integral. The sum of the weights at a fixed $a$ is bounded by $C_\gamma G(a)^\gamma$. The parentheses have $L^2$ norm at most $C\|f_0\|_4^2$. Hence the sum is at most $C_\gamma\|G\|_4^\gamma\|f_0\|_4^2$ for $0<\gamma\le2$, including equality. This proves the needed transport bound.

## 6. Application to every weak solution

For the given solution the periodic singular integral estimate gives $\|\nabla u\|_{L^\infty_tL^4_x}\lesssim M$. The scalar equation gives an absolutely continuous representative of every Fourier coefficient since $u\omega\in L^\infty_t L^2_x$. Density and the uniform bound give weak $L^4$ continuity, including $\|\omega_0\|_4\le M$.

Fix this $u$. Smooth it in space by nonnegative convolution and transport $\omega_0$ by each smoothed velocity. The bounds above hold uniformly, with $\|G\|_4\le CTM$. The coefficients are equicontinuous for each fixed frequency by the same product bound. A diagonal subsequence converges weakly in $L^4$ at every time and weakly star in $L^\infty_tL^4_x$ to a solution with the same initial trace and drift $u$, using strong convergence of the drifts in $L^1_tL^4_x$.

For completeness, uniqueness **with that fixed drift** follows directly. For a difference $h$ in $L^\infty_tL^4_x$ of zero initial trace, the spatial mollification $h_\delta$ obeys a transport equation with error
$$
 R_\delta(x)=\int \nabla\rho_\delta(z)\cdot(u(x)-u(x-z)) h(x-z)\,dz .
$$
It tends to zero in $L^1_t L^2_x$. Indeed the pointwise-in-time $L^2$ bound is $C\|\nabla u\|_4\|h\|_4$ by translation and Hölder. For smooth spatial inputs the limit is $-h\,\mathrm{div}\,u=0$, and spatial density preserving divergence, followed by dominated convergence in time, suffices. Testing the mollified equation in $L^2$ gives $\|h_\delta(t)\|_2\le\int_0^T\|R_\delta\|_2\,dt$. This proves uniqueness and identifies the weak limit. Lower semicontinuity on finite Fourier sums then gives the asserted bound for every $t$. We have used no uniqueness statement for the active equation.

## 7. Relation to previous estimates

[Ciampa, Crippa and Spirito](https://arxiv.org/abs/2402.07622), following Theorem 1.1, discuss extending logarithmic regularity to a Besov family. The statement answered here uses exactly the dyadic norm of the Commons card. [Huysmans and Said](https://arxiv.org/abs/2402.11642), Proposition 3.4, and [Brué et al.](https://arxiv.org/abs/2607.13751), Theorem 1.2, give related Euclidean Fourier estimates. The positive part above is a periodic argument using standard maximal function distortion, in the spirit of [Crippa and De Lellis](https://www.math.ias.edu/delellis/sites/math.ias.edu.delellis/files/Estimates_ODEs.pdf). We use the standard periodic Riesz transform theorem, Hardy–Littlewood maximal theorem and classical smooth 2D Euler well-posedness. [Submission 7110](https://github.com/OpenRSI-Foundation/physics-commons/issues/7110) treats increment and compactness estimates in a different problem. A spatial exponent inside an increment integral plays a different role from the summation exponent here. The distinguishing point is the active smooth counterexample on **both** sides of the square sum with all three inputs fixed.
