# Branch parameters for separated singularities in an unforced viscous flow

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Companion to [Band energy and nonlinear transfer](proof.md). Written with OpenAI Codex. Proposed proof for review.

## 1. What is imported

We use viscosity one until a final rescaling. The only unstable-profile input is on $\mathbb R^3$. We state it explicitly so the argument can be checked without taking the earlier torus extension on trust.

* Let $q(t,x)=t^{-1/2}Q(x/\sqrt t)$ be a real solenoidal solution of the projected unforced Navier–Stokes equation. We assume $Q$ smooth, $Q\in W^{6,4}$ and
$$
 Q(\xi)=a(\xi)+O(|\xi|^{-2}),\qquad
 a(x)=|x|^{-1}A(x/|x|),
$$
at infinity, with $a$ solenoidal, smooth off zero and nonzero. We use $P$ for the Leray projection.
* On solenoidal $L^2$ let
$$
 \mathcal L Z=\Delta Z+\tfrac12(1+\xi\cdot\nabla)Z
        -P\operatorname{div}(Q\otimes Z+Z\otimes Q).
$$
Assume a nonzero finite-dimensional smooth unstable space $X_+$ with Riesz projection $P_+$ and complement $P_s=I-P_+$, preserving reality after conjugate pairing. For some $0<\delta<1/16$ and $r>0$ use
$$
 \|e^{r\mathcal L}P_s\|_{H^2\to H^3}\le C(1+r^{-1/2})e^{\delta r/2},\qquad
 \|e^{-r\mathcal L}P_+\|_{H^2\to H^3}\le Ce^{-2\delta r}.
 \tag{1}
$$

These are the profile and spectral inputs from [Hou, Wang and Yang (HWY), Theorem 2, §2.1 and (2.29)–(2.31)](https://arxiv.org/abs/2509.25116v3). Their profile decomposition and regularity give the derivative integrability. One can choose $\delta$ smaller than a third of the least positive real part in the unstable spectrum. A zero leading datum would make $Q$ square integrable by the stated asymptotics, and the self-similar flow would have zero initial energy and finite integrated dissipation, hence would vanish, incompatible with the unstable input. The profile and its computer-assisted construction are external to this work. The formalization reported by [George et al.](https://arxiv.org/abs/2612.04720) concerns the unforced whole-space nonuniqueness theorem and uses some modified hypotheses. We use the stated HWY inputs directly and do not infer formal verification of our assumptions or extension from that paper.

In variables $\tau=\log t\le0$, $\xi=x/\sqrt t$, put
$$
 \mathcal I_b f(\tau)=e^{\tau\mathcal L}b+
 \int_{-\infty}^{\tau}e^{(\tau-s)\mathcal L}P_s f(s)\,ds
 -\int_\tau^0 e^{(\tau-s)\mathcal L}P_+ f(s)\,ds .
$$
Here $b\in X_+$ is real. This solves $\partial_\tau Z=\mathcal L Z+f$ with $P_+Z(0)=b$. From (1), for continuous solenoidal $f$,
$$
 \|\mathcal I_b f\|_X:=\sup_{\tau\le0}e^{-\delta\tau}\|\mathcal I_b f(\tau)\|_{H^3}
 \le C\left(\|b\|_{H^3}+\sup_{\tau\le0}e^{-\delta\tau}\|f(\tau)\|_{H^2}\right)
 \tag{2}
$$
by integrating $(1+r^{-1/2})e^{-\delta r/2}$ and $e^{-\delta r}$. We use translated and orthogonally conjugated copies of the profile and this operator. The constants are unchanged under these isometries.

## 2. A uniform localization statement

Fix a finite amplitude bound $M\ge1$. Choose a large $R\ge2$. Take any locally finite configuration of centers $x_i\in\mathbb R^3$ with pairwise distances at least $32R$. Each carries a frame $O_i\in O(3)$. In coordinates $y=O_i^T(x-x_i)$ use the same truncated datum
$$
 a_R(y)=\operatorname{curl}\{\rho(y/R)[a(y)\times y]\},
 \qquad \rho=1\text{ on }B_4,\quad \operatorname{supp}\rho\subset B_6 .
$$
Use a smooth radial cutoff. Since $\operatorname{curl}(a\times y)=2a+(y\cdot\nabla)a=a$, this equals $a$ on $B_{4R}$, also distributionally across the origin by the bounded potential. Add a solenoidal smooth marker $g_i$ supported in $6R<|y|<8R$ with
$$
 \|\nabla^j g_i\|_\infty\le C_j M R^{-1-j},\qquad 0\le j\le3 .
$$
Use a fixed collection of bounds $C_j$. Write $a_*$ for the sum of these framed data $O_i(a_R+g_i)(y)$, and $\mathcal A=e^{t\Delta}a_*$. In particular $a_*\in L^2_{\rm uloc}$, where the subscript denotes uniform bounds on translates of unit balls.

**Localization lemma.** For sufficiently large $R$ depending on $M$ and sufficiently small $\sup_i\|b_i\|_{H^3}$ there is an unforced mild solution $U$ on $0<t\le1$ for every family of real parameters $b_i\in X_+$. The data are independent of these parameters. The following conclusions are uniform in the number of centers, including countably infinite sets.

1. The solutions are smooth for positive times and have strong local $L^2$ trace $a_*$. They satisfy local energy equality, with a locally defined pressure up to time-dependent constants. Periodic configurations and parameter choices give periodic suitable Leray–Hopf solutions with energy equality per cell.
2. For a fixed framed configuration and markers the map from the entire parameter tuple to the trajectory is injective. Moving all centers and frames by a Euclidean isometry transports the solution, carrying along the frame-coordinate parameters. Relabeling has no effect.
3. At fixed $R$ the construction is measurable, continuous under uniform small changes of marker amplitudes for fixed shapes, and local in the following limiting sense. If two decorated configurations, including the parameters, agree on successively larger balls about zero, the difference of their velocities tends to zero on any fixed compact set at any fixed positive time. The convergence is uniform over such pairs.

This goes beyond the single-center calculation in [issue 640](https://github.com/OpenRSI-Foundation/physics-commons/issues/640). The point is that finite and infinite configurations use the same contraction bounds, including the nonlocal pressure. The empty configuration gives zero. The solutions are selected on the stated input class only. No unique global solution operator is assumed.

## 3. Estimates on a fixed physical radius

For $p=2,4$ set $\|v\|_{p,R}=\sup_x\|v\|_{L^p(B_R(x))}$ with ordinary Lebesgue measure. Define, for $0<t\le1$,
$$
 S_{p,R}(v,t)=t^{1/2-3/(2p)}\sum_{j=0}^3 t^{j/2}\|\nabla^jv(t)\|_{p,R},\qquad
 Y_R(F,t)=t^{1/4}\sum_{j=0}^3t^{j/2}\|\nabla^j F(t)\|_{2,R}.
$$
Dropping the subscript $R$ means the global spatial norm. On a single chart of radius $3R$ a supported field's global norm is bounded by a fixed multiple of the local one, by a fixed finite covering. This is why the norm uses balls of radius $R$ rather than unit balls.

After rescaling by $\sqrt t$ these are local $W^{3,p}$ and $H^3$ norms of $\sqrt t\,v$ and $tF$ on balls of radius $R/\sqrt t$. Products measured in $Y_R$ are bounded by the product of either two $S_{2,R}$ controls, two $S_{4,R}$ controls or one of each. Use local Sobolev bounds on unit-size subcharts and Leibniz. For the mixed term with three derivatives on the $W^{3,4}$ factor put the other in $L^4$; otherwise the lower derivatives of that factor are bounded. For the $H^3$ algebra bound one factor has at most one derivative and lies in $L^\infty$. The needed constants are uniform: pointwise estimates use unit balls and the supremum over centers, and the $L^4$ bound on each enlarged ball for an $H^3$ field follows by interpolation of the $L^\infty$ and local $L^2$ bounds. Sums of velocity factors are allowed with the sum of their controls. Smooth cutoffs on scale $R$ with bounded overlap are uniform multipliers.

Write
$$
 BF(t)=-\int_0^t e^{(t-s)\Delta}P\operatorname{div}F(s)\,ds .
$$
The kernel $K_t$ of the integrand without $F$ has for $j=0,1,2,3$
$$
 |\nabla^jK_t(x)|\le C_j(|x|+\sqrt t)^{-4-j}.
 \tag{3}
$$
Indeed each entry is a sum of first heat-kernel derivatives and time integrals from $t$ to infinity of third derivatives, by the Fourier multiplier for $P$. Differentiate and integrate $C_js^{-3-j/2}\exp(-|x|^2/(8s))$. In particular the $L^1$ derivative bounds are $C_j t^{-(1+j)/2}$, with $L^1$ tails outside distance $L$ bounded by $C_j L^{-1-j}$. This includes pressure.

If $Y_R(F,s)\le C_F s^\beta$ with $\beta\ge0$, then
$$
 S_{2,R}(BF,t)\le C C_F t^\beta.
 \tag{4}
$$
Indeed convolution with an integrable kernel costs its $L^1$ norm in $\|\cdot\|_{2,R}$ by Minkowski and translation. For $s<t/2$ put $j$ derivatives on the kernel and integrate $C C_F t^{-(1+j)/2}s^{\beta-1/4}$. For $s\ge t/2$ put them on the input and integrate $C C_F(t-s)^{-1/2}s^{\beta-1/4-j/2}$. Both give $O(C_F t^{\beta+1/4-j/2})$.

If the support of an output cutoff $\eta$ on scale $R$ is separated from the input by distance at least $L\ge cR$, then
$$
 S_{2,R}(\eta BF,t)\le C_c C_F L^{-1}t^{\beta+1/2}.
 \tag{5}
$$
For terms with $j$ derivatives on the kernel use its tail at distance $L$ and integrate $C C_F L^{-1-j}s^{\beta-1/4}$. Derivatives on $\eta$ cost $O(R^{-1})$ per order. This estimate is on the whole input at once and has no factor counting centers. For a ball strictly inside a region of agreement the same argument estimates derivatives there without an output cutoff.

## 4. Matching the heat trace and coupling the charts

In local coordinates take smooth radial cutoffs $\chi,\chi_0,\theta$ equal to one on balls of radii $R,R/2,2R$ and supported respectively in balls of radii $2R,3R/4,3R$. Denote their transported versions by the corresponding subscript $i$ and write $\chi_*=\sum_i\chi_i$. Use a smooth exterior cutoff $\zeta$ equal to one outside all $B_R(x_i)$ and zero in every $B_{9R/10}(x_i)$. For a vector field let $[U]_i(y)=O_i^T U(x_i+O_i y)$, and for tensors transform both indices. Write $\iota_i$ for transport from this chart to physical coordinates. All chart expressions in $y$ are whole-space expressions.

The following bounds hold with constants independent of the configuration:
$$
 H_i^0=\theta([\mathcal A]_i-e^{t\Delta}a),\qquad
 S_2(H_i^0,t)\le C_{m,M}(\sqrt t/R)^m,\qquad
 S_{4,R}(\zeta\mathcal A,t)\le C(1+M)(\sqrt t/R)^{1/4}.
 \tag{6}
$$
Indeed the difference of initial fields in a chart vanishes on $B_{4R}$. After scaling space by $R$ and multiplying velocities by $R$, the local $L^1$ norm on every unit ball is bounded by $C(1+M)$. In $B_3$ the difference after heating for $\sigma=t/R^2$ has derivatives bounded by $C_{j,M}\sigma^{-(3+j)/2}\exp(-c/\sigma)$, obtained by summing Gaussian bounds over unit cubes with a positive distance to the source. Absorb all powers into the exponential. On the exterior, cut the initial field into its parts inside radii $4R/5$ of the centers and a remainder vanishing inside $7R/10$. The first is separated and the second bounded by $C(1+M)/R$. Thus $t^{j/2}|\nabla^j(\zeta\mathcal A)|\le C_j(1+M)/R$; use the volume of a single $R$-ball. Also $\|\mathcal A(t)\|_{2,R}$ is bounded uniformly in $t$ for fixed $M,R$.

On each chart
$$
 S_4(q,t)\le C,\qquad S_4(\omega_R q,t)\le C_c(\sqrt t/R)^{1/8},\qquad
 q=e^{t\Delta}a+B(q^{\otimes2}),
 \tag{7}
$$
where $\omega_R$ is an exterior cutoff vanishing on $B_{cR}$. The first two bounds follow by scaling and interpolating a uniform $W^{6,4}$ bound with the $L^4$ tail $O((\sqrt t/R)^{1/4})$ of the cutoff profile. For the identity, $Q-e^\Delta a$ belongs to $L^2$ by the prescribed tail and $|\nabla a(x)|\lesssim |x|^{-2}$ away from zero. Hence $\|q-e^{t\Delta}a\|_2=O(t^{1/4})$; the forcing tensor is $O(t^{-1/4})$ in $L^2$. Apply the projected equation to this difference from positive time and send the starting time to zero.

Use the product space of chart unknowns $(Z_i,h_i)$ and one exterior unknown $w$, with maximum norm
$$
 \max\left(\sup_i\|Z_i\|_X,\quad
 \sup_{i,t}t^{-\delta} S_2(h_i,t),\quad
 \sup_t t^{-\delta} S_{2,R}(w,t)\right).
$$
Here $Z_i$ is solenoidal, $h_i$ is supported in $\overline B_{3R}$ and need not be solenoidal. Require $H^3$ continuity locally in positive time for each chart and $H^3_{\rm loc}$ continuity there for $w$. Weighted uniform limits preserve these properties, giving completeness. Set $z_i(t,y)=t^{-1/2} Z_i(\log t,y/\sqrt t)$. With each $F_i$ in **physical** coordinates define
$$
 v_i=q+z_i+H_i^0+h_i,\qquad F_i=\iota_i(\chi v_i^{\otimes2}),\qquad
 F=\sum_i F_i,\qquad U=\mathcal A+BF+w .
$$
The new variables, computed in order, are
$$
 w'=B[(1-\chi_*)U^{\otimes2}],\qquad
 h_i'=\theta[B(F-F_i)+w']_i .
 \tag{8}
$$
Write $\chi_t(\xi)=\chi(\sqrt t\,\xi)$ and $H_i'(\tau,\xi)=\sqrt t\,(H_i^0+h_i')(t,\sqrt t\,\xi)$. Complete the map by
$$
 \begin{aligned}
 J_i={}&(\chi_t-1)(Q^{\otimes2}+Q\otimes Z_i+Z_i\otimes Q)\\
 &+\chi_t\{Q\otimes H_i'+H_i'\otimes Q+(Z_i+H_i')^{\otimes2}\},\\
 Z_i'={}&\mathcal I_{b_i}[-P\operatorname{div}_\xi J_i].
 \end{aligned}
 \tag{9}
$$
This construction splits stresses inside a projected heat integral. No truncation of the final velocity or subtraction of pressure is used.

## 5. Uniform contraction

Take a ball of radius $\varepsilon$ and put $\lambda=R^{-1/8}$, $\mu=\varepsilon+\lambda\le1$. Constants may depend on $M$ and the profile. Use $d$ for the distance of two input tuples at fixed data and parameters, $\Delta_*$ for their difference. For fixed $M$ the exterior controls in (6) and (7) are $\le C_M\lambda t^\delta$.

* A ball of radius $R$ meets at most one of the source supports. Therefore $Y_R(F,t)\le C_M$ and $Y_R(\Delta_*F,t)\le C_M d t^\delta$. The annular part $F_{\rm ann}=\sum_i\iota_i((\chi-\chi_0)v_i^{\otimes2})$ has bounds $C_M\mu^2 t^{2\delta}$ and $C_M\mu d t^{2\delta}$ respectively. To see this, cut both factors off inside $B_{R/3}$ by a multiplier equal to one outside $B_{R/2}$ and use (7).
* The remaining core tensor is separated from $\zeta$ by $3R/20$. By (4)–(5), $\zeta BF$ has $S_{2,R}$ bound $C_M(\mu^2t^{2\delta}+R^{-1}t^{1/2})$ and difference bound $C_M(\mu d t^{2\delta}+R^{-1}d t^{1/2+\delta})$. Thus $\zeta U$ is controlled by $C_M\mu t^\delta$ in the sum of velocity spaces and its difference by $C_M d t^\delta$. Since $(1-\chi_*)\zeta^2=1-\chi_*$, (4) gives
$$
 S_{2,R}(w',t)\le C_M\mu^2 t^{2\delta},\qquad
 S_{2,R}(\Delta_*w',t)\le C_M\mu d t^{2\delta}.
$$
* In the $i$th chart the source $F-F_i$ is separated by at least $27R$ from $\theta_i$. Apply (5) and the bounded covering of $B_{3R}$ together with (6):
$$
 S_2(h_i',t)+\|H_i'\|_{H^3}\le C_M(\mu^2t^{2\delta}+R^{-1}t^{1/2}),
$$
$$
 S_2(\Delta_*h_i',t)+\|\Delta_*H_i'\|_{H^3}
 \le C_M(\mu d t^{2\delta}+R^{-1}d t^{1/2+\delta}).
$$
* The exterior factor $Q$ in the first line of (9) has the small cutoff norm of (7). The second line uses the previous estimates and quadratic products. As $R^{-1}\le\mu^2$ and $2\delta<1/2$, it follows that
$$
 \|J_i\|_{H^3}\le C_M\mu^2 t^{2\delta},\qquad
 \|\Delta_*J_i\|_{H^3}\le C_M\mu d t^{2\delta}.
$$

By (2) the output norm is bounded by $C_0(\sup_i\|b_i\|_{H^3}+\mu^2)$ and the output distance by $C_0\mu d$. Continuity in time follows by splitting off the short integrable end pieces of (2), (4), and applying local continuity with the spatial kernel tail on the remainder. Take $\varepsilon<\min(1/2,1/(8C_0))$, then $R$ so large that $\lambda\le\varepsilon$, then $\sup_i\|b_i\|_{H^3}\le\varepsilon/(2C_0)$. Thus we obtain a unique fixed point **in the construction with those parameters**.

## 6. Reconstructing velocities and pressure

At a fixed point add the linear tensor from $\mathcal L$ to $J_i$. The sum is $\chi_t(Q+Z_i+H_i')^{\otimes2}-Q^{\otimes2}$. After returning to physical variables, by heat uniqueness for a difference with $L^2$ norm $O(t^{1/4+\delta})$ at zero,
$$
 z_i=B([F_i]_i-q^{\otimes2}),\qquad
 q+z_i=e^{t\Delta}a+B[F_i]_i .
 \tag{10}
$$
Indeed both source tensors are $O(t^{-1/4})$ in $L^2$ on the chart. The heat projection commutes with chart transport. By (6), (8), (10) and $\theta=1$ on the support of $\chi$,
$$
 v_i=e^{t\Delta}a+B[F_i]_i+[\mathcal A]_i-e^{t\Delta}a+[B(F-F_i)+w]_i=[U]_i
$$
there. Hence $F_i=\chi_i U^{\otimes2}$, pointwise on its chart and zero outside. Summing and using (8) yields precisely $U=\mathcal A+B(U^{\otimes2})$. No residual force occurs. Conversely, $U$ determines each $F_i$, hence $z_i$ by (10) and $b_i=P_+Z_i(0)$. This proves injection. The Euclidean covariance and relabeling statements hold for the iteration from zero, hence for its limit.

By (4) the correction satisfies
$$
 \|U-\mathcal A\|_{2,R}\lesssim t^{1/4},\qquad
 \|\nabla(U-\mathcal A)\|_{2,R}\lesssim t^{-1/4}.
$$
The heat part has strong local $L^2$ trace and bounded local integrated Dirichlet energy by the heat energy identity with a larger spatial cutoff, using the uniform local $L^2$ bound. Thus $U$ has the same trace and the local energy bounds, uniformly over ball centers. At positive times $U$ is bounded in uniformly local $H^3$ on compact time intervals. For example, to bootstrap from integer $m\ge3$ one can restart the mild equation strictly inside such an interval and use spatial Hölder regularity: $H^3_{\rm uloc}$ gives bounded $C^{1,\alpha}$ for $\alpha<1/2$. If $m$ derivatives of the product are bounded and $\alpha$-Hölder, one more derivative uses the zero integral of $\nabla K_s$ and $\int |x|^\alpha|\nabla K_s(x)|dx\le C s^{-1+\alpha/2}$. A translation difference of the integrand gains $|h|^\beta$ with exponent $\alpha-\beta$ on $|x|$ for $0<\beta<\alpha$ by taking the minimum of the two Hölder bounds. Iteration on smaller intervals gives all spatial derivatives. Time regularity follows from the equation and spatial bootstrap.

For clarity, at almost every time $F^{\rm tot}=U^{\otimes2}$ has $\|F^{\rm tot}\|_{2,R}\lesssim t^{-1/4}$ by the estimates for $F$ and the exterior product. For pressure on any unit ball centered at $x_0$ apply $\partial_j\partial_k(-\Delta)^{-1}$ to a cutoff of $F^{\rm tot}_{jk}$ equal to it in $B_2(x_0)$ and supported in $B_3(x_0)$. For its complement use the same Newtonian Hessian kernel evaluated at $x-y$ minus its value at $x_0-y$. The difference at infinity is $O(|y-x_0|^{-4})$, summable against uniformly locally $L^1$ functions. The local part is bounded on $L^2$ by its Fourier multiplier. This gives pressure locally in $L^2_{t,x}$ up to spatial constants. Gradients agree on overlaps. To see compatibility with the projected equation, truncate $F^{\rm tot}$ at radii tending to infinity, apply the whole-space heat and pressure identities to each truncation, and pass on compact sets. For the heat integral use (3) and integrability of $t^{-1/4}$, and for the pressure gradient use the subtracted-kernel representation against test divergences. This excludes an unspecified harmonic pressure gradient. Compare the local pressure framework of [Bradshaw and Tsai](https://arxiv.org/abs/2001.11526).

Local energy equality follows from the positive-time identity by taking the initial time to zero. The bounds give $U\in L^{10/3}_{\rm loc}$ in spacetime up to zero and the pressure term is locally integrable against $U$. The initial energy converges in $L^1_{\rm loc}$. The same estimates give the periodic energy equality when the configuration is periodic, by integrating over a cell with periodic pressure. Equivalently, on periodic stresses the integrable kernel in (3) has periodic Fourier coefficients given by the projected heat multiplier (zero at frequency zero). There is no assumption of finite total energy on the nonperiodic whole space.

## 7. Dependence on remote and local changes

Changing a bounded marker amplitude by at most $\eta$ at every site changes the heat terms in (6) by $O_{R,M}(\eta)$ with the indicated powers of time. The same estimates as in §5 at identical input tuples bound the change of the map by $O_{R,M}(\eta)$ in the product norm. The common contraction factor gives continuity of fixed points, hence of velocities at each positive time.

For locality, first take any fixed finite number of iterations from zero. For pairs of configurations agreeing on balls of radii tending to infinity about the origin, we claim convergence of the differences on every fixed ball, in the following norms:

* maximum $X$ and weighted chart norms for centers in that ball,
* weighted exterior norm $\sup_t t^{-\delta}S_{2,R}$ with ball centers restricted to that ball.

Use induction. Heat differences on a fixed larger ball come from increasingly distant data, with Gaussian decay even after multiplication by inverse time powers. At the induction step the tensor differences on each fixed enlarged ball converge to zero in the local $Y_R$ norm weighted by $t^{-\delta}$, by the product estimates. To handle $B$, cut the input at a distance $L\gg R$ beyond the observation ball. On the near part use (4) with the small difference at this fixed enlargement. On the far part use (5) with the uniform **unweighted** input bound. After multiplying by $t^{-\delta}$ its cost is $O_{R,M}(L^{-1})$. First let the agreement radius grow and then send $L$ to infinity. This proves convergence for the velocities needed on the exterior. The exterior tensor differences obey the same smallness locally since $1-\chi_*$ there agrees for the two configurations. Repeat the near/far argument for $w'$ and the noncentral sources of each fixed chart in (8). In (9), all chart sources now converge in the weighted $H^3$ norm, including the terms evaluated outside the compact cutoff since the full chart unknowns are compared in $X$. Apply (2) to conclude the induction. The error after any fixed number of iterations is bounded by a common geometric sequence. Hence the locality holds for the fixed points, including pointwise local uniform convergence at positive times by Sobolev embedding.

The construction is Borel on locally finite marked configurations: enumerate within successive bounded boxes in a measurable order, use the countable chart variables and local function restrictions, and take limits of finite iterates. Convolutions and the linear integrals in (2) are measurable by truncation and approximation of their integrals. The preceding bounds give convergence on each compact positive-time interval locally in space. The final values are independent of enumeration. This finishes the localization lemma.
