# A strict-CFL convergence estimate for the triangular Godunov scheme

## 1. Result

This addresses a class within [PC-1661](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1661). It concerns the triangular form considered by [Baiti, Bressan and Jenssen, (1.4)–(1.8) and concluding discussion](https://arxiv.org/pdf/math/0502125). Variation growth in the approximations does not by itself decide strong convergence.

**Theorem.** Let the flux be
$$ {\cal F}(u,v)=(f(u),a v+g(u)) . $$
Assume smooth fluxes and an interval $I$ about the reference scalar state on which, for fixed positive constants,
$$ \delta\le f'\le1-\delta,\quad \delta\le a\le1-\delta,\quad
 |a-f'|\ge\gamma,\qquad f''\ge c>0 .                                  \tag{1} $$
The contact speed $a$ is constant. Either ordering is allowed. Take any sufficiently small BV initial data near the reference state on the real line, with values of the scalar component in a compact subinterval of $I$. Use the fully discrete upwind update with cell averages and equal space and time step $h$. For every compact spatial interval $K$ and finite time horizon $T$, the reconstructed states satisfy, for small $h$,
$$
 \sup_{0\le t\le T}\|(u^h,v^h)(t)-(u,v)(t)\|_{L^1(K)}
 \ \le\ C_{K,T}\sqrt h\,(1+|\log h|),                                 \tag{2}
$$
where $(u,v)$ is the small-BV vanishing-viscosity evolution. Use right-continuous time slabs. There is no hypothesis on the number or spacing of interactions or on the variation of the averaged contact component. A uniformly concave scalar flux is covered by reflecting $u$ and its flux. Several distinct constant contact speeds, each separated from the scalar range and the others, follow by applying the argument to each equation $v^i_t+a_i v^i_x+g_i(u)_x=0$.

The main ingredients are a uniform bound on the error of the scalar **primitive**, a cancellation converting the forcing error to a telescoping difference, and binomial smoothing of the remaining discrete derivative. Estimating the forcing by scalar $L^1$ error alone would lose a factor of order $h^{-1/2}$.

## 2. Exact and discrete states

Use $x_i=ih$, $t_j=jh$, cells $(x_{i-1},x_i)$, and $S z_i=z_{i-1}$, $P_b=I+b(S-I)$. The numerical arrays, initialized by exact cell averages, obey
$$ u_{j+1}^h=u_j^h+(S-I)f(u_j^h),\qquad
 v_{j+1}^h=P_a v_j^h+(S-I)g(u_j^h).                                  \tag{3} $$
The first stays in the scalar data range and is TV diminishing. Indeed each updated value interpolates two adjacent values with a secant speed in $[0,1]$, and the differences evolve by a conservative nonnegative transport. Thus $\|u_{j+1}^h-u_j^h\|_{1,h}\le Ch$, where $\|w\|_{1,h}=h\sum_i|w_i|$. The flux formula makes sense for every contact value. With a scalar range where (1) holds, all Riemann waves have speeds in $(0,1)$, including the contact.

For the exact solution we use the small-BV viscosity theorem of [Bianchini and Bressan](https://annals.math.princeton.edu/2005/161-1/p06), namely uniform bounded variation and $L^1$ Lipschitz continuity in time. Its hypotheses hold near the constant state by strict hyperbolicity and smoothness. One may also localize data to constants outside a larger interval by finite propagation for the exact small-BV semigroup and (3), retaining small variation. The first component is the scalar entropy solution by decoupling of the viscous equation. Bars denote its and the contact solution's cell averages at the observation times. We only use the BV and time estimates for the exact pair and for the scalar numerical component.

Let $U_0$ be a Lipschitz primitive of $u_0$. Extend the scalar flux outside a compact interval containing the data range in its interior by uniformly convex quadratic continuations, agreeing in value and first derivative (one can match second derivatives too). This extension is used **only** for the scalar variational representation. It leaves all scalar solutions and updates under consideration unchanged. The conjugate $F=f^*$ of the extension has Lipschitz derivative with constant at most the reciprocal of the extended convexity bound. Use the classical Hopf–Lax representation
$$ U(t,x)=\min_{0\le b\le1}\{U_0(x-tb)+tF(b)\},\qquad U_x=u,\quad U_t=-f(u). \tag{4} $$
Indeed the unrestricted minimizer has $F'(b)$ between the extreme data slopes by one-sided increments, so the restriction is harmless. Equation (4) fixes the additive constant in time. Set $U^h_{0,i}=U_0(x_i)$ and
$$ U^h_{j+1,i}=U^h_{j,i}-h f(u^h_{j,i}),\qquad
 u^h_{j,i}=(U^h_{j,i}-U^h_{j,i-1})/h. $$
The latter equality persists by (3). Define $D_{j,i}=U^h_{j,i}-U(t_j,x_i)$ and $z_j=u^h_j-\bar u_j=(I-S)D_j/h$.

## 3. A logarithmic bound for the primitive

We claim
$$ \|D_n\|_\infty\le C h(1+\log(n+1)) .                                \tag{5} $$
By conjugacy the discrete primitive update is minimization over $b\in[0,1]$ of $(P_b U^h_j)_i+hF(b)$. The maximizing slope in the dual expression for $f$ is a permitted speed. Iteration on a finite binary tree represents the value at $(n,i)$ as the infimum of
$$
 \mathbb E\left[U_0(x_i-h K_n)+h\sum_{m=1}^n F(b_m)\right],
 \qquad K_m=\sum_{r=1}^m X_r ,
$$
where $X_m$ takes values zero and one with conditional mean $b_m$ chosen from the previous outcomes. The index $m$ counts backward steps. Backward induction proves the representation also for past-dependent controls.

**Lower comparison.** Put $p_m=K_m/m$. For $m\ge2$, Taylor expansion around $p_{m-1}$ gives
$$ m F(p_m)\le (m-1)F(p_{m-1})+F(p_{m-1})
       + F'(p_{m-1})(X_m-p_{m-1})+C/m . $$
Condition on the past and use the supporting line at $p_{m-1}$, evaluated at $b_m$. The expected last two non-error terms together are at most $F(b_m)$. The first step costs at most a constant extra since $F$ is bounded on $[0,1]$. Hence $\mathbb E[nF(p_n)]\le\mathbb E\sum_m F(b_m)+C(1+\log n)$. On each path (4) with $b=p_n$ bounds the terminal value plus $nhF(p_n)$ from below by $U(t_n,x_i)$. This gives one inequality in (5).

**Upper comparison.** Round $n$ times a minimizer in (4) to an integer $k\in[0,n]$. This changes the comparison value by at most $Ch$ by Lipschitz continuity of $U_0$ and $F$ on the ranges used. Use a uniformly shuffled list of $k$ ones and $n-k$ zeros. With $r$ draws remaining, the next conditional probability is the fraction of remaining ones. This fraction has mean $k/n$ and variance at most $1/(4r)$, by nonpositive pair covariances in sampling without replacement (for $n=1$ it is deterministic). Taylor at $k/n$ bounds its expected cost by $F(k/n)+C/r$. The terminal displacement is exactly $hk$. Summing yields (5), with $n=0$ immediate.

## 4. Flux consistency on exact averages

There exist arrays $\rho_j,\sigma_j$ with
$$ \|\rho_j\|_{1,h}+\|\sigma_j\|_{1,h}\le Ch                           \tag{6} $$
such that
$$
 \begin{split}
 U(t_{j+1},x_i)&=U(t_j,x_i)-h[f(\bar u_{j,i})+\rho_{j,i}],\\
 \bar v_{j+1}&=P_a\bar v_j+(S-I)[g(\bar u_j)+\sigma_j] .
 \end{split}                                                          \tag{7}
$$
Use the face fluxes averaged over the time step minus fluxes of the left cell averages at its start, with left traces at $x_i$. Integrating the weak equation over a cell and time slab gives the second identity. For clarity one can first integrate at almost every pair of faces shifted left by the same amount and pass to the fixed faces from the left. Spatial BV gives left limits for almost every time, and bounded convergence applies to fluxes. The analogous left limit in the time integral of $U_t=-f(u)$ gives the first identity by continuity of $U$. At each time, the difference between a left face trace (value approached from the cell to the left) and the current average in that cell is bounded by its variation. Summing with weight $h$ costs $O(h)$. Replacing current averages by their initial values on that time step costs $O(h)$ in the same norm by exact time continuity. Lipschitz continuity of the flux on the exact range gives (6). This argument treats every time slab, including interactions.

## 5. Exact cancellation of the accumulated forcing error

For $\varphi=f,g$ put $\varphi[x,y]=\int_0^1\varphi'(y+\theta(x-y))\,d\theta$, including the diagonal. Use pointwise arrays
$$ c_j=f[u_j^h,\bar u_j],\qquad d_j=g[u_j^h,\bar u_j],\qquad
 A_j=\frac{d_j}{a-c_j}. $$
The denominator has absolute value at least $\gamma$ by (1) and continuity on the interval. Thus $A$ is bounded and Lipschitz in its two arguments. In particular
$$ \|A_j\|_\infty+\operatorname{TV} A_j\le C,\qquad
 \|A_{j+1}-A_j\|_{1,h}\le Ch .                                        \tag{8} $$
Only the scalar variation estimates enter.

Subtract (7) from the primitive update. Since $P_aD_j=D_j-ah z_j$,
$$ (D_{j+1}-P_aD_j)/h=(a-c_j)z_j+\rho_j .                             \tag{9} $$
For $e_j=v^h_j-\bar v_j$, (3) and (7) give $e_{j+1}=P_a e_j+(S-I)(d_j z_j-\sigma_j)$. Write $E_j=A_jD_j$. Equations (8)–(9) give the exact decomposition
$$
 \begin{split}
 d_j z_j-\sigma_j&=(E_{j+1}-P_a E_j)/h+R_j,\\
 R_j&=-A_j\rho_j-\sigma_j+
 \frac{(A_j-A_{j+1})D_{j+1}+[P_a,A_j]D_j}{h},\\
 [P_a,A_j]D_j&=a(SA_j-A_j)\,S D_j .
 \end{split}                                                          \tag{10}
$$
For $nh\le T$ let $\Lambda_h=1+|\log h|$. By (5), (6), (8) and the spatial difference norm $h\operatorname{TV} A_j$, $\|R_j\|_{1,h}\le C_T h\Lambda_h$. The leading term in (10) telescopes because $P_a$ commutes with $S$ and $E_0=e_0=0$:
$$ e_n=(S-I)E_n/h+\sum_{j=0}^{n-1} (S-I)P_a^{n-1-j}R_j .                \tag{11} $$

The convolution kernel of $P_a^m$ is binomial. Its adjacent differences have total absolute sum twice its largest mass by unimodality. This maximum is at most $C_a/\sqrt{m+1}$, for example by Fourier inversion using
$|1-a+a e^{i\theta}|^2=1-4a(1-a)\sin^2(\theta/2)$ and bounding the resulting Gaussian integral on $[-\pi,\pi]$. Thus the sum in (11) costs at most $C_T h\Lambda_h\sqrt n\le C_T\sqrt h\Lambda_h$ in global $\ell^1_h$. This is where strict interior contact speed matters.

The remaining difference in (11) has local $\ell^1_h$ norm at most a constant times the local norm of $z_n$ on one extra cell plus $\operatorname{TV}(A_n)\|D_n\|_\infty$. To bound the first term, on any finite block sum $h z_{n,i}^2=z_{n,i}(D_{n,i}-D_{n,i-1})$. Discrete integration by parts including the two end terms gives
$$ h\sum_{\rm block}z_{n,i}^2\le
 \|D_n\|_\infty(\operatorname{TV} z_n+2\|z_n\|_\infty)\le C_T h\Lambda_h . $$
Cauchy–Schwarz on any fixed compact interval gives a scalar $L^1$ error of at most $C_{K,T}\sqrt{h\Lambda_h}$. This controls both the first component and the endpoint term of (11). Exact BV cell averaging and exact time translation cost an additional $O(h)$ on each slab. This proves (2) and hence strong local spacetime convergence.

## 6. Scope

For instance take $f(u)=\log((2+e^u)/3)$ near zero and $a=1/4$ or $2/3$, with any smooth $g$. Both orderings satisfy (1) in a sufficiently small fixed interval. To impose the global speed normalization of the formal milestone, one may smoothly continue the scalar derivative outside a slightly larger interval by interpolation to the value $f'(0)$ in a range strictly separated from $a$, then integrate. This changes neither the scalar updates nor the exact small-data solution. The uniformly convex continuation in §2 is a separate device for evaluating the primitive.

At $a=1$ the binomial derivative estimate fails, consistently with [the earlier endpoint counterexample, 918](https://github.com/OpenRSI-Foundation/physics-commons/issues/918). For general coupled systems the proof supplies neither the scalar variational formula nor the fixed convolution in (11). No conclusion about convergence in that full class is claimed.
