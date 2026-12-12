# Conditional rigidity with a moving transverse fluid

PC‑3128 · Main extension of [local rigidity](local.md). Work on the unit three-torus, using the same small-viscosity sequence for all terminal points. No convergence of the velocity sequence is required.

## Theorem

Let the deterministic incompressible Navier–Stokes solution have the form
$$
 u_j(r,x_1,y)=(U_j(r,y),b_j(r,y)),\qquad y\in\mathbb T^2,\quad 0\le r\le T
$$
and viscosity $\nu_j\downarrow0$. Take smooth periodic starts for each $j$ of uniformly bounded total kinetic energy and a common smooth low-mode force $(f,h)$ independent of $x_1$. Then $b_j$ solves forced two-dimensional Navier–Stokes and $U_j$ solves the **exact** equation
$$
 \partial_r U_j+b_j\cdot\nabla U_j=\nu_j\Delta U_j+f .
 \tag{5}
$$
We use $Sc=1$. Suppose that, for a single constant $K$,
$$
 b_j=B_j+e_j,\qquad \operatorname{div}B_j=\operatorname{div}e_j=0,\qquad
 \|\nabla B_j\|_\infty\le K,\qquad \|e_j\|_\infty\le K\sqrt{\nu_j}.
 \tag{6}
$$
Use smooth decompositions for each $j$. It suffices that spatial increments of $b_j$ be bounded by $K(|z|+\sqrt{\nu_j})$ uniformly in time. In fact mollify at $\sqrt{\nu_j}$, using cancellation to estimate the mollified gradient. There is **no** uniform derivative hypothesis on $U_j$ or $e_j$.

Suppose at a fixed $0\le s<T$ the backward kernels converge weakly on a measurable set of terminal points of positive volume, along a common sequence. For the longitudinal displacement observe its real lift, or assume its drift part lies in a common interval of length strictly below one, in which case the torus kernel suffices. For example, the latter follows from a uniform longitudinal speed bound with $2(T-s)\sup_j\|U_j\|_\infty<1$. Then the limiting kernels on that set are Dirac almost everywhere.

The class includes any one fixed smooth transverse initial velocity and smooth transverse force on a fixed finite interval, by smooth two-dimensional Euler evolution and the periodic smooth inviscid limit. More explicitly subtract the smooth Euler reference in $H^m$, $m\ge4$, with the same start and force. The transport commutator and viscosity sign give $Y'\le C_T Y+C_m Y^2+C_T\nu_j$ for the difference norm $Y$, using the reference through $H^{m+2}$. A bootstrap on $Y\le1$ gives $Y\le C'_T\nu_j$, hence (6). A direct example with unbounded transverse gradients starts with a transverse heat shear of amplitude $\sqrt{\nu_j}$ and frequency $\lceil\nu_j^{-2}\rceil$ in addition to a parallel smooth forced shear. The small shear obeys (6) as the remainder even though its initial gradient diverges. One may impose arbitrary smooth longitudinal profiles with the energy bound. The longitudinal velocity is transported by the actual transverse fluid, with the pressure determined by the transverse system.

## 1. The conditional mean determines the final profile locally

Use the backward transverse process $Y_r$ from $y$ at $T$, with drift $-b_j$ in increasing backward elapsed time, and noise coefficient $\sqrt{2\nu_j}$. The drift contribution to the longitudinal displacement is $\int_s^T U_j(r,Y_r)\,dr$ up to the known sign. Write $g_j(y)$ for its conditional mean. The longitudinal Brownian endpoint vanishes in probability. Incompressibility makes the transverse process preserve volume in law. Thus the shear integral has bounded second moment after spatial averaging, by the energy estimate. Lifting as in [the local proof](local.md), $g_j$ converges in $L^1(E)$ on the transverse set $E$ where convergence was specified, taking positive-measure longitudinal sections as there.

Let $\chi_j(r;y)$ be the deterministic backward path under $B_j$ alone, with terminal point $y$. Write $l_j=\sqrt{\nu_j}$. By (6), the lifted difference between $Y_r$ and $\chi_j$ is bounded, simultaneously in $r$, by $C_T l_j(1+\sup |W|)$ by Gronwall. Itô's formula in (5) with equal diffusivities gives
$$
 \mathbb E_y U_j(r,Y_r)= U_j(T,y)-\int_r^T\mathbb E_y f(q,Y_q)\,dq .
$$
In particular
$$
 g_j(y)=(T-s)U_j(T,y)-\int_s^T(q-s)f(q,\chi_j(q;y))\,dq+O(l_j)
 \tag{7}
$$
uniformly. The integral term as a function of $y$ has uniformly bounded Lipschitz norm by (6). Equality of the two diffusivities is used here.

## 2. Localizing any putative spread

If the limiting law is non-Dirac on a set of positive measure, the transverse coordinates cannot account for it, by the path estimate. At longitudinal test frequencies in a countable separating set, some characteristic function has modulus bounded below one by a fixed amount on a positive-measure subset. For the lift take rational frequencies and for the torus take integer characters. Consequently for large $j$ there are sets $B_j^*\subset E$ of measure at least $p>0$ on which a single such modulus for the drift contribution is at most $1-\eta$ with $\eta>0$. This follows by dominated convergence of the indicators with a slackened bound and removal of the small Brownian displacement. The modulus is unchanged by any deterministic recentering.

Select $y_j\in B_j^*$ by the argument of §2 of [local.md](local.md). The only change to the weighted bound is to center the initial profiles at $\chi_j(0;y_j)$, permissible because that map preserves volume. We may impose
$$
 \int_{\mathbb R^2}(1+|z|^2)^{-4}
 |U_j(0,\chi_j(0;y_j)+l_j z)|^2\,dz\le C,\qquad |g(y_j)|\le C ,
$$
where $g$ is the $L^1(E)$ limit. On each fixed rescaled ball about $y_j$ the missing part of $E$ has vanishing measure, and $g_j(y_j+l_j z)-g(y_j)$ tends to zero in integrated absolute value on the good part. Define
$$
 c_j=\frac{g(y_j)+\int_s^T(q-s)f(q,\chi_j(q;y_j))\,dq}{T-s},
 \quad
 A_j(r,z)=U_j(r,\chi_j(r;y_j)+l_jz)-c_j+
            \int_r^T f(q,\chi_j(q;y_j))\,dq .
$$
Thus $c_j$ is bounded and (7) shows that $A_j(T,\cdot)$ converges locally to zero **in measure**. The speed in the shifted frame satisfies
$$
 \partial_r A_j+(d_j+e_j^*)\cdot\nabla A_j=\Delta A_j+F_j,\qquad
 |F_j(r,z)|\le C l_j |z|.
$$
Here $d_j$ is the difference of $B_j$ at the two spatial points divided by $l_j$, and $e_j^*$ is $e_j/l_j$ at the shifted point. Both are solenoidal, $|d_j|\le K|z|$, $\|\nabla d_j\|_\infty\le K$ and $|e_j^*|\le K$. The source is the difference of the two values of $f$.

## 3. A weighted backward estimate without differentiating the small remainder

Use either weight $w_p=(1+|z|^2)^{-p/2}$ with $p=4,5$. For $v=w_p A_j$,
$$
 v'=-Lv-d_j\cdot\nabla v+R,\quad L=-\Delta,\qquad
 \|R\|_2\le C(\|\nabla v\|_2+\|v\|_2+l_j).
$$
Indeed $\nabla\log w_p$ is bounded and decays as $1/|z|$, hence the product with $d_j$ is bounded. All weighted second derivative ratios are bounded and $\||z|w_p\|_2<\infty$. Include the bounded remainder drift in $R$. Integration by parts is legitimate for each smooth periodic lift with these weights, or by cutoff and passage to infinity.

Put $D=\|v\|_2^2+l_j^2$ and $P=\|\nabla v\|_2^2$. Skewness of $d_j\cdot\nabla$ and Young's inequality give
$$
 D'+P\le C D,\qquad P'\le -\|Lv\|_2^2+C(P+D).
$$
For the second inequality use $|\langle Lv,d_j\cdot\nabla v\rangle|\le C K P$ by one integration by parts. Thus $D$ and $\int_0^T P$ are bounded uniformly, and $P$ is bounded uniformly on $[\delta,T]$ for every $\delta>0$, by choosing a good earlier time and integrating. At time $T$ the local convergence in measure upgrades to local $L^2$ convergence by local $H^1$ compactness. The uniform bound with $p=4$ controls the tail for $p=5$. Hence $D(T)\to0$ for $p=5$.

For the latter weight let $N=P/D$. On the augmented Hilbert space use $V=(v,l_j)$ and $\mathcal L=(L,0)$ acting diagonally. Differentiation gives
$$
 N'\le -2\|(\mathcal L-N)V\|^2/D+
 2\langle(\mathcal L-N)V,(R,0)\rangle/D+C K N
 \le C(N+1).
$$
Also $(\log D)'\ge-C(1+N)$. If $D(r_j)$ stayed bounded below at times $r_j\ge\delta$, the bounds above would bound $N(r_j)$, hence $N$ through $T$, and would force $D(T)$ to stay positive. We conclude that $D$ tends uniformly to zero on each $[\delta,T]$. This is the essential backward step. No unique-continuation theorem for a limiting rough drift is assumed.

## 4. Evaluating the fields along trajectories

From $y_j$ the rescaled path $Z_r=(Y_r-\chi_j(r;y_j))/l_j$ starts at zero in backward time. Its lifted drift is the negative of $d_j+e_j^*$, and its diffusivity is one. The bound on the drift gives uniform moments of every order for $\sup|Z_r|$. The probability density at time $r<T$ has supremum at most $C/(T-r)$ independently of $j$. For clarity, the evolution and its adjoint are mass-preserving diffusion with divergence-free drift up to time reversal and change of drift sign. In two dimensions the Nash inequality $\|q\|_2^4\le C\|q\|_1^2\|\nabla q\|_2^2$ follows by splitting the Fourier integral at a radius and optimizing. The energy identity gives the $L^1$ to $L^2$ norm bound $C/\sqrt{\Delta r}$, also for the adjoint. Split the time interval in half and use duality. For each fixed $j$ coefficients are smooth bounded on space, and approximation of the point mass gives the density bound.

With this density $p_r$, Cauchy–Schwarz gives
$$
 \mathbb E|A_j(r,Z_r)|\le\|w_5 A_j(r)\|_2
 \left(\|p_r\|_\infty\mathbb E w_5(Z_r)^{-2}\right)^{1/2}
 \le C (T-r)^{-1/2}\sqrt{D(r)}.
$$
Integration tends to zero since $D$ is bounded even at zero and tends to zero at every fixed positive time. Consequently the longitudinal drift integral at the selected points converges in mean absolute deviation from a deterministic, possibly moving number. The character modulus tends to one, a contradiction. The proof also works for any earlier lag at those same selected centers.

## 5. Interpretation

This excludes a class with arbitrarily strong longitudinal velocity oscillations and genuine nonlinear transverse transport. It allows fine transverse structure with no uniform gradient bound if its speed is at most a fixed multiple of the diffusion length per unit time after subtracting a uniformly Lipschitz motion. For a general three-dimensional flow neither the triangular velocity form nor (6) is guaranteed. In the longitudinal component the pressure gradient vanishes exactly here. A rough longitudinal pressure source in (7) would be a substantive change.

For related backward uniqueness in a different setting see [Lei, Yang and Yuan](https://arxiv.org/abs/2311.02429). We prove the weighted frequency estimate used here directly. [Drivas and Eyink](https://arxiv.org/abs/1606.00729) study the relation between scalar dissipation and backward dispersion. [Ruffenach, Simonnet and Valade](https://arxiv.org/abs/2509.15683) analyze a different passive-scalar construction. We make no claim of priority for the backward method.
