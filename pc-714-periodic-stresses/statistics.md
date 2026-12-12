# Exact finite-order matching with a fixed future Reynolds-force gap

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Mathematical application for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Developed with OpenAI Codex.

## 1. A quantitative distinction

On the cubic three-torus fix $\nu>0$. For a probability law on unforced Navier–Stokes trajectories write
$$
 m=\mathbb E u,\qquad \mathcal R=\mathbb E(u\otimes u)-m\otimes m,\qquad
 J_\psi=\int_0^T\!\int \mathcal R:\nabla\psi\,dx\,dt
$$
for smooth solenoidal tests supported at positive times in $(0,T)$. This tests the projected Reynolds force $-P\operatorname{div}\mathcal R$ acting on the mean flow. Our inputs are spatial tensors of initial velocity at **all** tuples of points through a chosen order $N$. Equivalently for the smooth finite laws below one can use all products of linear observations up to that order. No resolution cutoff is imposed on those observations.

**Theorem.** Assume the whole-space inputs and [periodic transfer](periodic.md). In any nonempty open ball of mean-zero solenoidal initial velocities in $L^2$, there are $T>0$, a single test $\psi$ and $c>0$ with both properties:

1. For an initial law of two atoms in that ball, two laws of suitable Leray–Hopf solutions with this *same entire initial law* give different $J_\psi$. One initial atom is rough.
2. For **every** finite $N\ge1$, there are two finite ensembles of smooth solutions on $[0,T]$, all their initial velocities in that ball, matching the stated tensors exactly through order $N$, but with $J_\psi$ differing by at least $c$. The test, time and separation do not depend on $N$. The two measures on initial fields can also be made arbitrarily close in every finite-order Wasserstein distance based on $L^2$.

Consequently no deterministic rule using those order-$N$ inputs has worst-case error less than $c/2$ over these smooth ensembles, for any $N$. This also rules out a uniform finite-order approximation even if a predictor chooses its order adaptively subject to a common finite cap. It does **not** rule out pointwise convergence for a fixed ensemble. See [the companion enclosure result](enclosures.md).

The first statement concerns selection among weak solutions. In the second, every realization has a unique strong evolution on the interval, and the two initial laws differ. There is no common bound on high Sobolev norms as $N$ varies. The observable is one fixed, non-gradient component in a weak sense. The theorem does not require stationarity or isotropy.

## 2. A Reynolds force that survives the pressure projection

Choose a smooth solenoidal $g$ in the ball with positive margin to its boundary. By §8 of the transfer proof choose two distinct solutions $U,V$ sharing a datum $a_*$ strictly inside the ball and satisfying (1) there. Let $G$ be the strong solution starting at $g$. Choose $2T$ within all three intervals of existence. The branches are distinct on every initial subinterval, since equality there would propagate by smooth forward uniqueness from a positive time.

Give $U,G$ equal weights in one law and $V,G$ equal weights in another. Their initial laws coincide. The stresses are $(U-G)^{\otimes2}/4$ and $(V-G)^{\otimes2}/4$. Suppose their projected divergences agreed on $(0,T)$. Subtracting the equations, the difference $d=U-V$ would satisfy
$$
 \partial_t d-\nu\Delta d+P\operatorname{div}(G\otimes d+d\otimes G)=0,\qquad d(0)=0.
$$
Indeed all other terms are exactly the hypothesized cancellation. Test by $d$ on $[s,t]$ for $s>0$. The transport term integrates to zero and the remaining term is bounded by $\|\nabla G\|_\infty\|d\|_2^2$. Grönwall and the strong trace as $s\downarrow0$ give $d=0$, a contradiction. Thus a solenoidal $\psi$ exists with absolute difference $D_*>0$ in $J_\psi$. One can take a spatial trigonometric polynomial: the smooth test can be Fourier truncated in $C^1$ without losing nonzero pairing. One can even use one real solenoidal Fourier component and a time weight supported where its pairing has fixed sign.

This argument tests the actual term in the averaged equation. Merely finding unequal tensors would not exclude a difference entirely absorbed into the pressure.

## 3. Small corrector data evolve smoothly

For clarity we give the stability fact used to turn a signed interpolation identity into probability laws of strong solutions. After reducing $T$ if needed **before** choosing $\psi$, smooth solenoidal data sufficiently close to $g$ in $L^3$ admit smooth solutions on $[0,T]$. Here is a direct argument with constants depending on the torus and viscosity.

On a short interval use the norm $X_T(f)=\sup_{0<t\le T}t^{1/4}\|f(t)\|_6$ with the weighted quantity tending to zero at the origin. Heat smoothing gives $X_T(E_{\nu t}a)\le C\|a\|_3$ and the vanishing follows by smooth approximation. The heat evolution of $g$ has arbitrarily small norm for small $T$. For the bilinear projected heat integral use the kernel estimate (4) of [the transfer proof](periodic.md), with time $\nu(t-s)$. Its $L^{6/5}$ bound is $C(t-s)^{-3/4}$ on short intervals. Hence
$$
 t^{1/4}\|B_\nu(f\otimes h)(t)\|_6
 \le C X_t(f) X_t(h)\ t^{1/4}\int_0^t(t-s)^{-3/4}s^{-1/2}\,ds
 \le C' X_t(f)X_t(h).
$$
This gives a contraction for the stated data. The $L^3$ trace is strong by using the $L^1$ kernel bound and $X_t(f)\to0$. For smooth data this solution agrees near zero with the ordinary smooth solution by the same contraction estimate. It stays smooth up to $T$: on any interval separated from zero the $L^6$ norm is bounded, and the contraction in continuous $L^6$ from a positive restart time has lifespan bounded below in terms of that bound (integrate $(t-s)^{-3/4}$). Positive-time smoothing then applies. Its energy is bounded by its initial energy.

## 4. Exact positive matching

Fix $N$. For a small time shift $0<\epsilon<T$ set
$$
 v=V(\epsilon),\quad d_\epsilon=U(\epsilon)-V(\epsilon),\quad
 L_\epsilon=1+|\log \epsilon|,\quad B_\epsilon=\epsilon^{-\delta/2}.
$$
By (1) of the transfer theorem, $\|d_\epsilon\|_3=O(\epsilon^\delta)$ and $\|v\|_3=O(L_\epsilon^{1/3})$. Introduce distinct nodes in each variable
$$
 s_i=\frac{i}{(N+1)L_\epsilon},\quad r_j=\frac{j B_\epsilon}{N+1},\qquad 0\le i,j\le N .
$$
Define the smooth grid fields
$$
 a_{ij}=g+s_i(v-g)+r_j d_\epsilon.
$$
Uniformly in the grid they approach $g$ in $L^3$, since the two errors are $O(L_\epsilon^{-2/3})$ and $O(\epsilon^{\delta/2})$. Thus they generate smooth solutions through $T$ by §3, and are eventually in the ball. The shifted fields $U(\epsilon),V(\epsilon)$ are also in the ball by the strong trace and generate the shifted solutions on $[0,T]$.

Let $\ell_i$ and $m_j$ be the two sets of Lagrange cardinal polynomials. Set
$$
 c_{ij}=\ell_i(1)[m_j(1)-m_j(0)].
$$
For any polynomial observation $P$ of degree at most $N$ on the affine plane of fields, tensor interpolation gives the exact identity
$$
 P(U(\epsilon))-P(V(\epsilon))=\sum_{ij}c_{ij}P(a_{ij}).
 \tag{2}
$$
In particular $\sum c_{ij}=0$. For fixed $N$, $\ell_i(1)=O_N(L_\epsilon^N)$ by scaling to the fixed nodes $i/(N+1)$, while $m_j(1)-m_j(0)=O_N(B_\epsilon^{-1})$ by the mean value theorem at the scaled nodes. Hence
$$
 \sum |c_{ij}|\le C_N L_\epsilon^N \epsilon^{\delta/2}\longrightarrow0.
$$
No uniform bound on $C_N$ is needed. Write $c=c^+-c^-$ entrywise and $m_c=\sum c^+=\sum c^-$. The two positive probability measures on smooth initial fields
$$
 \mu_\epsilon=\frac{\delta_{U(\epsilon)}+\delta_g+\sum c^-_{ij}\delta_{a_{ij}}}{2+m_c},
 \qquad
 \lambda_\epsilon=\frac{\delta_{V(\epsilon)}+\delta_g+\sum c^+_{ij}\delta_{a_{ij}}}{2+m_c}
$$
match all the required observations by (2). This works simultaneously for every choice of sample points and components because the interpolation coefficients do not depend on $P$. It also matches arbitrary linear spatial derivative observations in products of the same degrees. Any fixed finite set of initial time-jet orders can be included by first increasing $N$: differentiation of the projected equation raises the polynomial degree by at most one per derivative.

Evolve the atoms. The grid contributions to the linear and quadratic expectations tend to zero in $L^\infty_tL^2_x$ and $L^\infty_tL^1_x$ respectively by their vanishing total mass and the uniform initial energy bound. On the support of $\psi$ the shifted solutions converge smoothly to $U,V$. The two values of $J_\psi$ therefore differ in absolute value by a number tending to $D_*$, and we may take $c=D_*/2$ in the theorem for every $N$. Coupling the two principal atoms, matching the common $g$ and coupling the remaining equal masses arbitrarily proves the Wasserstein assertion. The lower error bound is the triangle inequality.

## 5. Relation to the original problem

The argument works at **any fixed positive viscosity**, with the ball centered near any prescribed smooth background. For example, the box size times the initial root-mean-square speed divided by viscosity can be made uniformly large over both input ensembles by the choice of ball. This assertion concerns that dimensionless number only. Neither a viscosity-independent gap on a fixed time window nor fully developed turbulent statistics follows.

[Schöpke, issue 84](https://github.com/OpenRSI-Foundation/physics-commons/issues/84) and [Titov, issue 638](https://github.com/OpenRSI-Foundation/physics-commons/issues/638) address different information classes. Here there is a common kinetic-energy bound, no layered ansatz and no random amplitude with unbounded support. In exchange, only a prescribed finite order at the initial time is matched in the smooth example. The rough example matches the full initial law. The interpolation argument works with other branching constructions whenever the required initial convergence rates and small-corrector well-posedness hold.
