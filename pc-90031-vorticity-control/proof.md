# Vorticity, short channels and exact stopping by the two ends

Denis Titov · Independent researcher · PC-90031 · Partial result

## 1. Claims in the energy class

Use the formulation in [Li's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/690) on $Q=(0,L)\times(-1,1)$, viscosity one. The initial space $V$ consists of divergence-free $L^2$ fields with zero normal trace on the horizontal walls. The velocity is in $C_tV\cap L^2_tH^1$, is zero on these walls almost everywhere in time, and solves the unforced Navier–Stokes equations with a distributional pressure inside $Q$. The two end traces are free. No bound on their size is imposed.

Write $P$ for the orthogonal projection onto solenoidal fields tangent to **all** sides and $d_L(a)$ for the infimum of the times of exact stopping from $a$. We allow the value zero. Define
$$
 W(a)=\|\operatorname{curl}a\|_{\dot H^{-1}_D(Q)}
 =\sup_{\phi\in H^1_0,\ \|\nabla\phi\|_2\le1}
       |\langle\operatorname{curl}a,\phi\rangle|=\|Pa\|_2 .
$$
All spatial norms here are unnormalized. The equality follows by the stream function representation $Pa=(\psi_y,-\psi_x)$ with $\psi\in H^1_0(Q)$ and $-\Delta\psi=\operatorname{curl}a$. In particular $(I-P)a$ is a harmonic gradient tangent to the horizontal walls. This also follows from orthogonal projection onto gradients of $H^1(Q)$ modulo constants.

**Theorem 1 (reduction and robustness).** For all $a\in V$,
$$
 d_L(a)=d_L(Pa).
$$
More generally, if $Pa_j\rightharpoonup Pa$ weakly in $L^2$, then
$$
 \limsup_j d_L(a_j)\le d_L(a).
$$
There is no bound on the potential parts. In particular every irrotational datum can be stopped exactly by every positive deadline. For any $M,T>0$, finitely many small low coefficients of the vorticity suffice on $W\le M$. More precisely, for some $N,\delta>0$, if $W(a)\le M$ and the first $N$ coefficients of the vorticity in the Dirichlet expansion below have Euclidean norm below $\delta$, then $d_L(a)<T$.

**Theorem 2 (size and geometry).** Let $0<s<T$. Let $r(b,s)>0$ be any small-data stopping radius for length $b$ with deadline $s$ as in Section 2. Expand $\psi$ in the Dirichlet sine basis of $Q$. Suppose its horizontal indices are multiples of $m\ge1$ (take $m=1$ without any assumption). Put
$$
 \lambda_m=(m\pi/L)^2+\pi^2/4.
$$
The following strict inequality suffices for exact stopping by $T$,
$$
 W(a)<r(L,s)\exp(\lambda_m(T-s)).
 \tag{1}
$$
For $0<L\le1$ one may replace $r(L,s)$ in (1) by
$r(1,s)\sqrt{L/(1+2L)}$. In particular, for the supremum $R_L(T)$ of radii in **unnormalized** $W$ for which every datum in the open ball can be stopped by $T$,
$$
 \liminf_{L\downarrow0} L^2\log R_L(T)\ \ge\ \pi^2 T .
 \tag{2}
$$
Thus every flow of bounded $W$ stops by a prescribed deadline in all sufficiently short channels. Even at fixed length, arbitrarily large rotational data are allowed at high horizontal repetition. Condition (1) only restricts the rotational part. It does not require the full flow to have any reflection symmetry.

**Theorem 3 (a fixed subspace).** For every $L$ and every $T>0$, all fields $a=(g(y),0)+h$ with $g\in L^2(-1,1)$ even and $h\in V$ irrotational can be stopped exactly, with no amplitude condition. This uses the heat equation moment argument in [Section 6](#6-even-shears).

An infimum smaller than a deadline suffices because one can append the zero solution. We make no attainment claim at a positive infimum. Our results leave open the case of arbitrary large rotational flows at fixed $L,T$. In the notation above the unrestricted problem is whether $d_L$ vanishes identically.

## 2. Small data, extensions and joins

We use the local statement of [Coron, Marbach, Sueur and Zhang, Proposition 1.9 and Remark 1.12](https://arxiv.org/pdf/1801.01860). For any $b,s>0$ there is $r(b,s)>0$ for which every initial datum of norm less than $r(b,s)$ can be stopped by time $s$. Here are details of how to obtain exactly the version we need from [Imanuvilov, Theorem 1 and Condition 1](https://www.numdam.org/item/COCV_2001__6__39_0.pdf). They also provide the extension for our stability proof.

Embed the channel as the straight portion of a smooth bounded annular tube $D$ with two boundary components. For example take a smooth simple closed centerline with a straight segment longer than the channel by collars on both sides and with tubular radius greater than one (scale a rounded track with a straight portion). Use signed distance $y$ to the centerline and arc length $x$ on it. Choose the straight portion so that the coordinates coincide with the physical ones on the channel and both collars.

Any $a\in V$ has stream function $\Psi\in H^1$ normalized to zero at the lower wall and equal to a constant $q$ at the upper wall, with $|q|+\|\Psi\|_{H^1}\le C_b\|a\|_2$. Indeed the rotated field is curl free on the rectangle, and tangency makes the two traces constant. When $a\in H^1$ with no slip, $\Psi$ is $H^2$ with zero gradient on the walls. Extend the function along the collars by $3\Psi(-x,y)-2\Psi(-2x,y)$ on the left and its reflected counterpart on the right. Use collars of width less than $b/2$. Values and first derivatives match at the joins. Use a smooth cutoff in $x$ to interpolate to $q\eta(y)$ with $\eta(-1)=0,\eta(1)=1,\eta'(\pm1)=0$. Continue this last function around the bend. Taking the physical rotated gradient gives a bounded linear extension $E$ in $L^2$, also bounded into $H^1_0(D)$ on no-slip $H^1$ data. The two wall constants need not agree. This accounts for nonzero through-flow.

Evolve $Ea$ freely on $D$ with zero boundary data up to $s/2$. The energy inequality gives a time in $(s/4,s/2)$ with $H^1_0$ norm at most $C_{b,s}\|a\|_2$. From that time use Imanuvilov's theorem with reference zero, horizon $s/2$, and distributed control supported in a ball in the return bend disjoint from $\overline Q$. The hypothesis on the boundary allows the two components. For sufficiently small data the controlled state vanishes exactly, and one can append zero. Restriction to the straight portion gives the assertion.

In every construction the controls in $Q$ are the resulting velocity traces at the open ends. Restriction of a force supported outside has zero interior force. A gradient on the inside is absorbed into pressure. At every restart we match the velocity in $L^2(Q)$. Integration against compactly supported solenoidal tests across each join has cancelling endpoint terms, so the distributional equation on the entire time interval follows by the pressure lemma (a spatial distribution annihilating divergence-free tests is a spatial gradient, with the same statement for time-dependent tests). No normal matching between an old exterior solution and a new one is required.

We use the usual two-dimensional energy theory on smooth bounded sets or the periodic strip, with no slip on solid walls. For clarity, the bounds for the only nonstandard evolution are given next. The same Galerkin argument with zero drift and an $L^2$ force gives the ordinary forced equation.
## 3. Tracking and a short pressure pulse

**Tracking lemma.** Let $u$ be any admissible trajectory of duration $S>0$ from $a$. If $e_j\in V$ tend weakly to zero, there are admissible trajectories from $a+e_j$ over the same time whose terminal velocities converge strongly to $u(S)$.

Set $A=Eu$ on $D$. Solve with initial data $Ee_j$ and homogeneous Dirichlet conditions
$$
 w_t-\Delta w+(A\cdot\nabla)w+(w\cdot\nabla)A+
 (w\cdot\nabla)w+\nabla p_w=0,\qquad \operatorname{div}w=0.
$$
Only the perturbation is evolved on $D$. The sum $u+w|_Q$ solves the required equation inside $Q$. By the two-dimensional inequality $\|w\|_4^2\le C\|w\|_2\|\nabla w\|_2$ (extend by zero and integrate the first derivatives of $|w|^2$ in the two directions),
$$
 \frac{d}{dt}\|w\|_2^2+\|\nabla w\|_2^2
 \le C\|\nabla A\|_2^2\|w\|_2^2 .
 \tag{3}
$$
Indeed only the term with the derivative on $A$ survives. The same estimate for a difference with drift $A+w_1$ gives uniqueness.

For detail, use Dirichlet Stokes eigenfunctions as Galerkin tests. Estimate (3) bounds $w$ in $L^\infty L^2\cap L^2H^1_0$, hence $w$ and the given $A$ lie in space-time $L^4$. All three tensor products are in space-time $L^2$, bounding $w_t$ in $L^2$ with values in the dual of the solenoidal $H^1_0$ space (spectral cutoffs contract the gradient norm). Each fixed coefficient is compact in continuous time, and the integrated squared tail past eigenvalue $\Lambda$ is bounded by $C/\Lambda$. This yields strong $L^2$ space-time convergence and passage to the weak equation with the specified initial coefficients. The energy-space time derivative gives a strongly continuous $L^2$ representative and permits testing by $w$, by time regularization. The periodic strip uses the same argument with the wall Poincaré inequality and the periodic version of the $L^4$ bound, obtained by cutting off a finite number of periods.

Apply this compactness argument again as $j\to\infty$. The weak initial limit is zero and its unique solution is zero. Thus the integrated squared norms tend to zero. Integrate (3) from a time in $(0,S/2)$ at which the squared norm is at most twice its average there. The terminal norm tends to zero, proving the lemma.

**Consequence.** If $a_j\rightharpoonup a$ in $V$, then $\limsup d_L(a_j)\le d_L(a)$. Take a trajectory stopping from $a$ strictly before any prescribed time greater than $d_L(a)$, track it and use Section 2 for the remaining fixed positive time. Zero itself can be followed for a positive time if needed.

**Pulse lemma.** If $h\in V$ is irrotational, one can reach $a+h+o_{L^2}(1)$ from $a$ in duration $\tau\downarrow0$. Extend $a,h$ to $D$ and solve the homogeneous-boundary evolution with force $Eh/\tau$. In $Q$ this equals $\nabla\chi/\tau$ for a harmonic $\chi$ (the rectangle is simply connected). Replace the pressure by $p-\chi/\tau$ on $Q$. No body force remains.

In rescaled time $r=t/\tau\in[0,1]$ denote the auxiliary velocity by $U_\tau$. Its diffusion and convection terms carry the same factor $\tau$. The energy estimate gives
$$
 \sup_r\|U_\tau(r)\|_2\le\|Ea\|_2+\|Eh\|_2,\qquad
 \tau\int_0^1\|\nabla U_\tau\|_2^2\,dr\le C(a,h).
$$
For each fixed smooth compactly supported solenoidal test, integrated diffusion contributes $O(\sqrt\tau)$ and convection contributes $O(\tau)$ by moving one derivative onto the test. By density in the space of solenoidal fields tangent to the boundary this proves weak convergence to $Ea+rEh$, uniformly in $r$ against each fixed $L^2$ test in this space. For this density on the tube one can flatten the stream function to its respective boundary constants in vanishing collars and smooth it, using zero-trace approximation after subtracting a smooth function constant in those collars. The energy bound at time one now gives
$$
 \limsup_{\tau\downarrow0}\|U_\tau(1)\|_2^2
 \le \|Ea\|_2^2+2\int_0^1(Eh,Ea+rEh)\,dr
 =\|Ea+Eh\|_2^2 .
$$
Weak convergence is therefore strong at the endpoint. In particular the boundary layer costs no finite velocity error in this limit. We will always use a **positive** pulse time and a genuine terminal correction.

Apply the consequence of tracking to these post-pulse states and let $\tau$ decrease to zero. This gives $d_L(a)\le d_L(a+h)$. Reverse the pulse from $a+h$ to obtain equality. This proves the first two assertions of Theorem 1 by choosing $h=Pa-a$ and applying weak upper semicontinuity to $Pa_j$.

Let $\phi_i$ be the $L^2$-normalized Dirichlet sine products in order of nondecreasing eigenvalue $\mu_i$ and set $c_i=\langle\operatorname{curl}a,\phi_i\rangle/\sqrt{\mu_i}$. They are exactly the coefficients of $Pa$ in the orthonormal rotated-gradient basis. If the finite-coefficient assertion failed for $N=j,\delta=1/j$, boundedness and convergence on each basis vector would give $Pa_j\rightharpoonup0$, contradicting Theorem 1. The cutoff here is existential.

## 4. Reflection and the size bound

Start with $Pa$. On the doubled period extend $(u,v)$ across $x=L$ by $(-u,v)(2L-x,y)$ and repeat. Normal traces match since $Pa$ has zero normal component at both ends. Equivalently extend the Dirichlet stream function oddly. Evolve freely on the periodic strip of period $2L$ with no slip on the horizontal walls. Reflection acts on vectors by changing the horizontal sign. Uniqueness preserves this symmetry and also the translation period $2L/m$ in Theorem 2. The horizontal average of $u$ vanishes by reflection, and that of $v$ is constant in $y$ by divergence and vanishes at the walls. These are identities for the nonlinear solution, including all generated harmonics.

Horizontal Poincaré on nonzero multiples of $m\pi/L$ and vertical Dirichlet Poincaré yield
$$
 \|\nabla U\|_2^2\ge\lambda_m\|U\|_2^2 .
$$
The squared norm on the full period is twice that on $Q$ throughout the evolution. The energy identity gives
$$
 \|U(t)|_Q\|_2\le e^{-\lambda_m t}W(a).
$$
With (1) we can choose $t$ slightly smaller than $T-s$ and still enter the stopping ball. Thus $d_L(Pa)<T$, which implies $d_L(a)<T$. In particular we have lost no fixed fraction of the deadline in removing the potential part.

For $L\le1$, restrict the periodic solution at that time to $(0,1)\times(-1,1)$. Its squared norm is bounded by
$$
 2\lceil1/(2L)\rceil e^{-2\lambda_m t}W(a)^2
 \le(1+2L)L^{-1}e^{-2\lambda_m t}W(a)^2.
$$
Stop there by the fixed unit-channel theorem and restrict back. This gives the stated replacement of the radius. Taking $m=1$, then a lower limit at fixed $s$, yields $\pi^2(T-s)$ in (2). Finally take $s\downarrow0$. No uniform estimate on small-time control cost is used.

## 5. Scope at fixed length

For any $0<\alpha<T$ and all sufficiently large integers $m$, **every** field supported in the indicated rotational subspace with $W(a)\le\exp(\alpha(m\pi/L)^2)$ stops by $T$. Choose $s<T-\alpha$ in (1). One example uses a normalized stream function proportional to $\sin(m\pi x/L)\sin(\pi(y+1)/2)$. More generally any number of vertical indices and horizontal multiples are permitted. The initial tangential trace need not match no slip at time zero. The result extends to weak neighborhoods on bounded rotational balls by Theorem 1.

The argument gives no uniform decay rate growing with amplitude for fixed low horizontal indices. In particular projecting out a potential flow does not remove the curl of a large shear.
## 6. Even shears

Theorem 1 reduces this assertion to $(g,0)$. Seek $u=(G(t,y),0)$ with pressure $-x f(t)$. It suffices to solve $G_t-G_{yy}=f(t)$ with Dirichlet walls, initial $g$ and terminal zero. The normalized even eigenfunctions are $\cos(q_n y)$ with $q_n=(n+1/2)\pi$, $n\ge0$. Put $\nu_n=q_n^2$ and $b_n=2(-1)^n/q_n$. In reverse time the required moments are
$$
 \int_0^T e^{-\nu_n t}f(T-t)\,dt=-e^{-\nu_n T}g_n/b_n,
 \qquad g_n=\int_{-1}^1 g(y)\cos(q_n y)\,dy .
 \tag{4}
$$
Odd modes stay zero. We include a proof of simultaneous solvability because inverting arbitrarily many finite systems one at a time would leave a gap.

Let $H$ be the closed span of the exponentials in $L^2(0,\infty)$. On a finite span the squared norm of extracting coefficient $n$ equals the corresponding diagonal entry of the inverse Gram matrix. The Cauchy determinant for entries $1/(\nu_i+\nu_j)$ gives the bound
$$
 2\nu_n\prod_{j\ne n}\left|\frac{\nu_j+\nu_n}{\nu_j-\nu_n}\right|^2
 =2\cosh^2 q_n .
$$
The product over all other indices majorizes any finite one. Indeed, in the product for $\cos\sqrt{x}$ the omitted-factor denominator at $x=\nu_n$ has absolute value $q_n/2$ by differentiation. At $-\nu_n$ the corresponding numerator is $\cosh(q_n)/2$. Equivalently the cosine product follows by dividing Euler's sine products at $2z$ and $z$.

For any $t>0$ the translation $S_t p=p(t+\cdot)$ on $H$ is compact. Its expansion by coefficient extraction has summable operator norms bounded termwise by $e^{-\nu_n t}\cosh(q_n)/q_n$. The same series represents each element analytically on the right half-plane, by convergence on compact subsets and $L^2$ convergence away from zero. Hence $\|S_T\|<1$. Otherwise compactness gives a unit vector with zero norm on $(0,T)$, impossible by analyticity. Thus
$$
 \|p\|_{L^2(0,T)}\ge \gamma_T\|p\|_H,\qquad
 \gamma_T=(1-\|S_T\|^2)^{1/2}>0 .
$$
On finite combinations $p=\sum c_n e^{-\nu_n t}$, pair the coefficients $c_n$ with the right side of (4). Cauchy–Schwarz bounds the resulting functional by
$$
 \gamma_T^{-1}\left(\sum_{n\ge0}\frac{2\cosh^2(q_n)e^{-2\nu_nT}}{b_n^2}\right)^{1/2}
 \|g\|_2\|p\|_{L^2(0,T)} .
$$
The Riesz representative in the closed span on $(0,T)$ supplies $f(T-\cdot)$. The heat energy solution lies in the required class and all terminal coefficients vanish. The end values are the same $G$ at each end. In the pure shear ansatz any nonzero odd initial component survives at every finite time, since the uniform pressure gradient does not act on it. This last observation is restricted to that ansatz.

## 7. Limits of the result

The local theorem is external input. The moment calculation is classical in method and is included to give a concrete subspace with zero infimal time. The main claims for review are the invariant infimum with weak stability, the unbounded rotational families, and the length-uniform estimate (2). A bound on end traces or on pressure could invalidate the pulse construction. Neither is imposed in the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90031). No convergence argument removes an interior force from the global theorem with a phantom force.
