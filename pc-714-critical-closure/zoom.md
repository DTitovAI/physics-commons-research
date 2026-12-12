# Local comparison at a moving viscous scale

Working proof for PC‑714 · 12 December 2026 · Denis Titov (DTitovAI), Independent researcher · Developed with OpenAI Codex · Local research draft

This lemma supplies a time window for the [fixed pair of random fields](fixed-pair.md). It also removes the concentration restriction on the [periodic upper bound](moving-cut.md) in a specified viscosity-dependent window. No general long-time uniqueness premise is needed.

## 1. A bound independent of a constant background velocity

Let $0<h<1/2$ and $[a]_h\le H$ on $\mathbb R^3$, or on a periodic space by lifting. Take bounded, uniformly continuous, solenoidal starts. Use the unforced projected mild equation, fixing the zero-acceleration convention for nondecaying velocities. For $0<\nu\le1$ and
$$
 t(\nu t)^{-(1-h)/2}\le c(h,H)
 \tag{20}
$$
there is a unique bounded mild solution on $[0,t]$ with
$$
 [u(s)]_h\le C(h,H),\qquad
 \|\nabla u(s)\|_\infty\le C(h,H)(\nu s)^{(h-1)/2},\quad 0<s\le t .
 \tag{21}
$$
The constants do not depend on $\|a\|_\infty$. In particular, on a fixed cube every Leray–Hopf solution coincides with it in that interval by relative energy, since the gradient bound is integrable at zero.

Here are details of the estimates. Write $G_r$ for the heat kernel at time $r$ with viscosity one, $K_r$ for the kernel of $e^{r\Delta}\mathbb P\operatorname{div}$. For $j=0,1$ and $0\le\gamma<1+j$,
$$
 \int |z|^\gamma|\nabla^j K_r(z)|\,dz\le C_\gamma r^{(\gamma-1-j)/2}.
 \tag{22}
$$
Indeed the kernel consists of first derivatives of $G_r$ and the integral of third derivatives of $G_\rho$ over $\rho\ge r$. Scaling gives (22), including absolute convergence of the heat integral. The strict inequality $2h<1$ is useful here. The kernels have integral zero. The local contraction in bounded uniformly continuous fields follows from $\|K_r\|_1\le C r^{-1/2}$, with continuation while velocity stays bounded. For smooth starts bounded derivatives persist on local intervals by differentiating the mild formula and absorbing the highest derivative on short subintervals.

First take such smooth starts. For a path $X(r)$ with $X(s)=x$, $X'=u(r,X(r))=c(r)$, use translated coordinates $y+X(r)$ without subtracting $c(r)$ from the unknown. In those coordinates the nonlinear term is the projected divergence of $(u-c)\otimes(u-c)$ with a minus sign: the cross term exactly cancels translation as $u$ is solenoidal. This change of variables is valid with time-dependent translation since no time derivative of a subtracted velocity is taken. It can also be checked by variation of constants with a spatially constant drift. In the formula evaluated at $y=0$ both factors are velocity increments. To estimate the gradient differentiate in $y$ at fixed path, putting the derivative on the kernel. With $M=\sup_{0\le r\le s}[u(r)]_h$ and $\ell=(\nu s)^{1/2}$ this gives
$$
 \begin{split}
 |u(s,x)-(G_{\nu s}*a)(X(0))|&\le C_h M^2 s\ell^{2h-1},\\
 \|\nabla u(s)\|_\infty&\le C_h H\ell^{h-1}+C_h M^2 s\ell^{2h-2}.
 \end{split}
$$
The second integral converges since $h>0$. For separations $\rho\le\ell$ use the gradient estimate. For $\rho\ge\ell$ the two starting feet are at distance at most $(\rho^{1-h}+(1-h)Ms)^{1/(1-h)}$ by the differential separation inequality. The heat convolution has seminorm at most $H$. Dividing the first estimate at both points by $\rho^h$ therefore gives the larger-distance bound
$$
 H(1+(1-h)Ms\ell^{h-1})^{h/(1-h)}+2C_h M^2s\ell^{h-1}.
$$
Choose a fixed bootstrap value for $M$ larger than twice the linear bounds and then take $c(h,H)$ small. Since $s\ell^{h-1}$ is increasing this proves (21). The same trajectory formula bounds $\|u(s)\|_\infty$ by $\|a\|_\infty+C_h M^2s\ell^{2h-1}$, so the solution continues. Mollify the starts and pass to a bounded mild limit by the contraction on successive intervals for each fixed positive viscosity and finite starting amplitude. This proves the lemma for the asserted initial class. On the torus use the strong reference as a weak cross test first from positive times, then let the initial time decrease to zero through good energy times. The $L^2$ convergence to the start follows from weak continuity and the energy inequality. This gives the stated weak–strong comparison.

## 2. A local limit under very large translations of velocity

Fix viscosity one and a time $\tau_*>0$ satisfying (20) for the chosen uniform $H$. Suppose $a_j$ are individually bounded, with a common $h$ seminorm bound, and converge locally uniformly to a bounded start $a_*$, with no common global supremum assumed. Then the corresponding solutions converge locally uniformly in space and time through $\tau_*$ to the bounded mild solution for $a_*$.

Indeed $|a_j(x)|\le C(1+|x|^h)$. For the solution at a given $x$, subtract the constant tensor $u_j(s,x)^{\otimes 2}$ inside the nonlinear convolution. The uniform seminorm and (22) bound the integrand by
$$
 C\big((r-s)^{h-1/2}+|u_j(s,x)|(r-s)^{(h-1)/2}\big)
$$
at output time $r$. Gronwall for this integrable convolution kernel gives $\sup_{s\le\tau_*}|u_j(s,x)|\le C(1+|x|^h)$. For example, absorb the last term on successive sufficiently short time intervals. Space equicontinuity holds by (21). Restart the mild formula between two close times to obtain time equicontinuity on compact sets from the heat increment bound $O(|\Delta t|^{h/2})$ and the same integral estimate. Extract a locally uniform subsequential limit. The kernels against growth $1+|x|^{2h}$ are integrable in space and time by (22), so the mild equation passes to the limit by domination. Repeating the convolution inequality for this limit, its initial heat term is now uniformly bounded since $a_*$ is bounded. The limit is therefore globally bounded and unique in that class. The same argument for each subsequence proves convergence.

In particular this reasoning is uniform when the compared bounded starts vary over any compact family in the local uniform topology with a common bound and seminorm. If it failed there would be a sequence of compared starts with a convergent subsequence contradicting the preceding conclusion. A global velocity constant may be removed by Galilean translation before applying this lemma.

## 3. Periodic consequence

Fix any sufficiently small positive $\lambda$ and let $t=\lambda\nu^{(1-h)/(1+h)}$. Then $t(\nu t)^{-(1-h)/2}=\lambda^{(1+h)/2}$. In this regime the conclusions (15)–(16) of [the smooth cutoff proof](moving-cut.md) hold for the larger cutoff range
$$
 1\le q\le c_{h,m,\lambda}\,\nu^{-1/(1+h)}
$$
when viscosity is sufficiently small. Constants now may depend on $\lambda$. To see this, everywhere in the original proofs we may allow $\nu tK^2\le B$ for a fixed finite $B$, allowing constants to depend on $B$. In the fast-cell lower bound this merely requires $B\delta^2$ small when choosing $\delta$. Here the ratio is fixed at $B=\lambda^{-(1+h)/(1-h)}$. Choose the prefactor of the cutoff small enough for $q\le N/4$ and for the rescaled time in the lower bounds to be below its smallness threshold.

Previously the restriction (14) arose solely from $J_q(w)$ with $w=u-v$. Now $\|\nabla H_q w\|_\infty\le C q^{1-h}$ directly by (21), (1) and kernel cancellation. Thus $|J_q(w)|\le C q^{1-h}N^{-2h}$ as needed. At $h=1/3$ we have $t=\lambda\sqrt\nu$. The range reaches a small constant times $\nu^{-3/4}$. For any fixed fourth-or-higher order of exact observations, the instantaneous flux error is comparable to $t q^{2/3}$. It tends to zero for $q=o(\nu^{-3/4})$ and need not vanish at a sufficiently small fixed positive multiple of $\nu^{-3/4}$. This concerns a short initial window with a fixed prefactor and dimensionless variables. It is not a determination of a physical dissipation length for a generic flow.

