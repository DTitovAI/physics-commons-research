# Transferring an unstable whole-space Navier–Stokes profile to the flat three-torus

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Research manuscript for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Developed with OpenAI Codex. Proposed proof for mathematical review.

## 1. Statement and dependencies

Consider the unforced incompressible Navier–Stokes equations in three space dimensions. Use viscosity one until the final rescaling. We give a transfer theorem under the following whole-space inputs.

* There is a real, solenoidal forward self-similar solution $q(t,x)=t^{-1/2}Q(x/\sqrt t)$ of the projected equation, smooth for $t>0$. Its profile belongs to $W^{6,4}(\mathbb R^3)$ and
$$
 Q(\xi)=a(\xi)+O(|\xi|^{-2})\quad (|\xi|\to\infty),
 \qquad a(x)=|x|^{-1}A(x/|x|),
$$
where $a$ is solenoidal and smooth away from zero.
* Write $P$ for the whole-space Leray projection, $\mathcal L_0=\Delta+\tfrac12(1+\xi\cdot\nabla)$ and
$$
 \mathcal L Z=\mathcal L_0 Z-P\operatorname{div}(Q\otimes Z+Z\otimes Q)
$$
on solenoidal $L^2$. The unstable subspace $X_+$ for eigenvalues with positive real part is nonzero and finite dimensional, with a real invariant splitting and smoothing estimates as specified in §2.

These inputs are taken from [Hou, Wang and Yang (HWY), arXiv:2509.25116v3](https://arxiv.org/abs/2509.25116v3), Theorem 2, §2.1, and (2.29)–(2.31). In particular the decomposition (2.4)–(2.5) and the proof of Proposition 3 give the asserted derivative integrability. Their computations are external inputs here. See also [George, Yang, Song, Hou and Anandkumar](https://arxiv.org/abs/2612.04720) for formalization of the whole-space construction. Neither citation verifies the transfer below.

**Transfer theorem.** Under these inputs, on every flat cubic three-torus there are a common mean-zero datum $a_*$ in $L^2\cap L^{3,\infty}$, a time $T>0$ and a continuum of different suitable Leray–Hopf solutions with no forcing. They have strong initial trace $a_*$, are smooth on $(0,T]$, and satisfy energy equality on $[0,T]$. For some $\delta>0$ each pair $u,v$ obeys
$$
 \|u(t)-v(t)\|_2\lesssim t^{1/4+\delta},\qquad
 \|u(t)-v(t)\|_3\lesssim t^\delta,\qquad
 \|u(t)\|_3\lesssim (1+|\log t|)^{1/3}
 \quad(t\downarrow0).
 \tag{1}
$$
The constants may depend on the torus and datum. There is no claim of distinct solutions from the same smooth datum. Here $L^{3,\infty}$ means weak spatial $L^3$.

[HWY, Remark 3](https://arxiv.org/pdf/2509.25116v3#page=20) raises the bounded-domain and periodic extensions. [Albritton, Bruè and Colombo](https://arxiv.org/abs/2209.03530) developed a gluing method for the forced problem. The point here is to localize the **tensor inside the projected heat integral**. The entire pressure contribution then appears in a summable kernel. We solve a coupled system, with the unstable component prescribed at the final similarity time as in HWY. Only the periodic case is treated.

## 2. Linear input in similarity variables

Write $\tau=\log t\le0$, $\xi=x/\sqrt t$. Let $P_+$ denote the sum of the unstable Riesz projections, $P_s=I-P_+$. These projections commute with the evolution, are bounded on $H^2$ and $H^3$ (the finite-dimensional range is smooth), and preserve reality when conjugate pairs are grouped. Choose
$$
 0<\delta<\min\{1/16,\ \tfrac13\min_{\lambda\in\sigma(\mathcal L|_{X_+})}\Re\lambda\}.
$$
The precise estimates used, for $r>0$, are
$$
 \|e^{r\mathcal L}P_s\|_{H^2\to H^3}\le C(1+r^{-1/2})e^{r\delta/2},\qquad
 \|e^{-r\mathcal L}P_+\|_{H^2\to H^3}\le C e^{-2\delta r}.
 \tag{2}
$$
These follow from HWY (2.29), (2.31) and finite-dimensional Jordan form. The complement may include neutral modes. Let $b\in X_+$ be real. For solenoidal continuous $f$ with $\sup_{\tau\le0}e^{-\delta\tau}\|f(\tau)\|_{H^2}<\infty$ define
$$
 \mathcal I_b f(\tau)=e^{\tau\mathcal L} b
  +\int_{-\infty}^\tau e^{(\tau-s)\mathcal L}P_s f(s)\,ds
  -\int_\tau^0 e^{(\tau-s)\mathcal L}P_+ f(s)\,ds .
$$
It solves $\partial_\tau Z=\mathcal L Z+f$ in distributions, $P_+Z(0)=b$. Integration of $(1+r^{-1/2})e^{-\delta r/2}$ and $e^{-\delta r}$ gives
$$
 \|\mathcal I_b f\|_{X}:=\sup_{\tau\le0}e^{-\delta\tau}\|\mathcal I_b f(\tau)\|_{H^3}
 \le C\big(\|b\|_{H^3}+\sup e^{-\delta\tau}\|f(\tau)\|_{H^2}\big).
 \tag{3}
$$
The integrable bounds give continuity in $H^3$. There is no use of a backward heat operator on the complement.

## 3. Periodic and whole-space estimates

Use $D=\mathbb R^3$ or $\mathbb T_R=(\mathbb R/16R\mathbb Z)^3$, $R\ge2$. In this proof integrals use ordinary Lebesgue measure, not probability measure. Denote the heat semigroup by $E_D$ and set
$$
 B_D F(t)=-\int_0^t E_D(t-s)P_D\operatorname{div} F(s)\,ds .
$$
Subscripts $T,\infty$ indicate the torus and whole space. The kernel $K_t$ of $-E_\infty(t)P\operatorname{div}$ satisfies
$$
 |\nabla^j K_t(x)|\le C_j(|x|+\sqrt t)^{-4-j},\qquad 0\le j\le3 .
 \tag{4}
$$
Indeed its entries are sums, up to signs and Kronecker factors, of first derivatives of the heat kernel and integrals from $t$ to infinity of third derivatives of the heat kernel. For the latter, bound the differentiated integrand by $C s^{-3-j/2}\exp(-|x|^2/(8s))$ and integrate. This is the Fourier multiplier identity for the projected divergence. The periodic kernel is its absolutely convergent periodization, by testing the Fourier coefficients, including zero mean. Both kernels have derivative $L^1$ bounds $C_j t^{-(1+j)/2}$.

For time slices put
$$
 S_p(g,t)=t^{1/2-3/(2p)}\sum_{j=0}^3 t^{j/2}\|\nabla^j g(t)\|_p,\qquad
 Y(F,t)=t^{1/4}\sum_{j=0}^3 t^{j/2}\|\nabla^j F(t)\|_2.
$$
They equal, up to equivalent norms, the $W^{3,p}$ norm of $\sqrt t\,g(t,\sqrt t\,\cdot)$ and the $H^3$ norm of $tF(t,\sqrt t\,\cdot)$. The rescaled torus has side at least $16R$. All cutoff functions below are fixed smooth cutoffs on scale $R$. They are bounded multipliers uniformly for $0<t\le1$. Products of factors controlled in either $S_2$ or $S_4$ obey a $Y$ bound by the product of the controls. In scaled variables this follows by Leibniz and Hölder for $4,4$, the algebra property for $2,2$, and boundedness of the derivatives up to order two of the $W^{3,4}$ factor for the mixed product, putting the $H^3$ factor in $L^4$ if all derivatives fall on the other factor. The local Sobolev constants are uniform by unit-size charts. We allow sums of such velocity factors, with cost the sum of their bounds.

If $Y(F,s)\le M s^\beta$ for $\beta\ge0$, then
$$
 S_2(B_D F,t)\le CM t^\beta .
 \tag{5}
$$
For $s\le t/2$ take $j$ derivatives on the kernel, obtaining $CM t^{-(1+j)/2}\int_0^{t/2}s^{\beta-1/4}ds$ in $L^2$. For $s\ge t/2$ take them on the source, obtaining $CM t^{\beta-1/4-j/2}\int_{t/2}^t(t-s)^{-1/2}ds$. Both bounds are $O(Mt^{\beta+1/4-j/2})$.

For input and output cutoffs separated by distance $\ge cR$ (periodic distance on the torus), the right hand side of (5) improves to
$$
 C_c M R^{-1}t^{\beta+1/2}.
 \tag{6}
$$
Indeed the restricted kernel derivative has both Schur integrals bounded by $C_cR^{-1-j}$, by (4) and integration outside $cR$. The derivative of any output cutoff costs another $R^{-1}$ per order. Integrate $CM R^{-1-j}s^{\beta-1/4}$ from zero to $t$, then rescale. The same estimate holds for
$$
 \theta(B_T-B_\infty)F
 \tag{7}
$$
with $F$ supported in $B_{2R}$ and $\theta$ supported in $B_{3R}$ in the central chart. In fact the central kernel cancels, and the sum over noncentral images is pointwise bounded by $C_j R^{-4-j}\sum_{n\ne0}|n|^{-4-j}$. Each source and target volume is $O(R^3)$. This estimates the nonlocal pressure as well as diffusion. In (7) the same compact tensor is periodized for $B_T$ and extended by zero for $B_\infty$.

## 4. Cutoffs and initial trace

Let $\chi$ equal one on $B_R$ and vanish outside $B_{2R}$, and $\theta$ equal one on $B_{2R}$ and vanish outside $B_{3R}$. Let $\chi_0$ equal one on $B_{R/2}$ and vanish outside $B_{3R/4}$. An exterior cutoff $\zeta$ equals one for $|x|\ge R$ and vanishes for $|x|\le 9R/10$. Use smooth cutoffs between zero and one. Distances are measured from the central point. Localized expressions on the chart are extended by zero or periodized as needed.

Use initial data
$$
 a_R=\operatorname{curl}\big[\rho(x/R)(a(x)\times x)\big],
 \qquad \rho=1\ \text{on }B_4,\quad \operatorname{supp}\rho\subset B_6 .
$$
Homogeneity $-1$ and $\operatorname{div}a=0$ give $\operatorname{curl}(a\times x)=2a+(x\cdot\nabla)a=a$. This holds across zero by integration on shrinking spheres since the potential is bounded. Thus $a_R$ has mean zero, is solenoidal, equals $a$ on $B_{4R}$ and is bounded by $C/|x|$ in the central cell. Set
$$
 A_R(t)=E_T(t)a_R,\qquad H_0(t)=\theta(A_R(t)-E_\infty(t)a).
$$
Hereafter $C$ is independent of $R,t$ unless specified. We have
$$
 S_2(H_0,t)\le C_N(\sqrt t/R)^N,\qquad
 S_4(\zeta A_R,t)\le C(\sqrt t/R)^{1/4}.
 \tag{8}
$$
For the first bound compare periodic initial data extended to all space with $a$. The difference vanishes on $B_{4R}$. For $|x|\le3R$ the convolutions against the difference are separated by at least $R$. For example, in coordinates $y=x/R$, $\sigma=t/R^2$, the two data scale as $R^{-1}$ times fixed functions of uniformly bounded unit-ball $L^1$ norms. The Gaussian derivative bounds on $B_3$ give $C_j\sigma^{-(3+j)/2}e^{-c/\sigma}$ for the difference in these coordinates, by summing over unit cubes. Rescaling gives the first estimate, since the exponential absorbs every power. For the second bound split the scaled periodic datum at radius $4/5$ with a smooth cutoff, leaving a bounded exterior datum and an integrable interior datum supported at positive distance from the support of $\zeta$. Thus $t^{j/2}\|\nabla^j(\zeta A_R)\|_\infty\le C/R$ there. Use the cell volume in the $L^4$ norm.

On the whole space, for any fixed $c>0$ a smooth exterior cutoff $\omega_R$ supported outside $B_{cR}$ on scale $R$ satisfies
$$
 S_4(q,t)\le C,\qquad
 S_4(\omega_R q,t)\le C_c(\sqrt t/R)^{1/8}.
 \tag{9}
$$
Indeed $\omega_R(\sqrt t\,\cdot)Q$ has $L^4$ norm $O((\sqrt t/R)^{1/4})$ by radial integration and uniformly bounded $W^{6,4}$ norm. Interpolation at order three proves (9). In particular the last terms of (8)–(9) are bounded by $C R^{-1/8}t^\delta$.

We also have the whole-space identity
$$
 q=E_\infty(t)a+B_\infty(q\otimes q).
 \tag{10}
$$
Indeed $Q-E_\infty(1)a\in L^2$ by the profile asymptotics, since the heat regularization differs from $a$ at infinity by $O(|x|^{-2})$ using the first derivative bound on $a$ and Gaussian tails. The physical difference has $L^2$ norm $O(t^{1/4})$ by homogeneity. The tensor has $L^2$ norm $O(t^{-1/4})$ by (9). Subtract the heat solution and use the projected equation on $[s,t]$, then let $s\downarrow0$. This avoids applying an $L^2$ initial-value argument to the infinite-energy profile itself.

## 5. The coupled map

Use the space $X$ of §2 for the solenoidal whole-space unknown $Z$. Write $z(t,x)=t^{-1/2}Z(\log t,x/\sqrt t)$. Use continuous physical $H^3$ fields for $h$ on the whole space supported in $\overline B_{3R}$ and $w$ on the torus, with norm $\|g\|_W=\sup_{0<t\le1}t^{-\delta}S_2(g,t)$. All continuity requirements are away from zero. These are Banach spaces, by local equivalence to continuous-function norms on each compact subinterval and the weighted supremum bound.

For a triple $(Z,h,w)$ define tensor and velocity candidates in the following order. A square of a vector always denotes its tensor square.
$$
 v=q+z+H_0+h,\qquad F=\chi v^{\otimes2},\qquad U=A_R+B_T F+w .
$$
Define the new exterior field and chart discrepancy by
$$
 w'=B_T[(1-\chi)U^{\otimes2}],\qquad
 h'=\theta\big[(B_T-B_\infty)F+w'\big].
 \tag{11}
$$
For the new inner field set $\chi_t(\xi)=\chi(\sqrt t\,\xi)$, $H'(\tau,\xi)=\sqrt t\,(H_0+h')(t,\sqrt t\,\xi)$ and
$$
 \begin{aligned}
 J={}&(\chi_t-1)(Q^{\otimes2}+Q\otimes Z+Z\otimes Q)\\
 &+\chi_t[Q\otimes H'+H'\otimes Q+(Z+H')^{\otimes2}],\\
 Z'={}&\mathcal I_b[-P\operatorname{div}_\xi J].
 \end{aligned}
 \tag{12}
$$
The order in (11)–(12) matters for the contraction estimates. Both occurrences of a primed field on a right hand side use the field just computed. There is no divergence condition on the auxiliary chart correction $h$. The tensor entering a projected divergence need not be solenoidal in either index.

## 6. Contraction with constants independent of the box

Take the closed ball of radius $\varepsilon$ in the maximum of the three norms, set $\lambda=R^{-1/8}$, $\mu=\varepsilon+\lambda\le1$, and denote the distance of two input triples by $d$. Write $\Delta_*$ for subtraction of the corresponding expressions with **the same** $b$. We list bounds including the powers of time, since smallness of the exterior in a time-independent norm alone would not suffice.

1. By (8)–(9) and the product estimates,
$$
 Y(F,t)\le C,\qquad Y(\Delta_*F,t)\le C d\, t^\delta .
$$
The tensor $F_1=(\chi-\chi_0)v^{\otimes2}$ is supported outside $B_{R/2}$. In estimating it we can multiply both factors by another cutoff equal to one there and vanishing on $B_{R/3}$. Consequently
$$
 Y(F_1,t)\le C\mu^2 t^{2\delta},\qquad
 Y(\Delta_* F_1,t)\le C\mu d\,t^{2\delta}.
$$
2. For $\zeta B_T F$ split $F=F_1+\chi_0v^{\otimes2}$. The second term is separated from $\zeta$ by $3R/20$. By (5)–(6),
$$
 S_2(\zeta B_T F,t)\le C(\mu^2t^{2\delta}+R^{-1}t^{1/2}),\qquad
 S_2(\zeta B_T\Delta_* F,t)\le C(\mu d\,t^{2\delta}+R^{-1}d\,t^{1/2+\delta}).
$$
After adding $\zeta A_R$ and $\zeta w$, the exterior $\zeta U$ is controlled in the sum of the velocity spaces by $C\mu t^\delta$, its difference by $Cd t^\delta$. Since $(1-\chi)\zeta^2=1-\chi$, (5) gives
$$
 S_2(w',t)\le C\mu^2 t^{2\delta},\qquad
 S_2(\Delta_*w',t)\le C\mu d\, t^{2\delta}.
$$
3. The image estimate (7) and (8) imply
$$
 \|H'(\tau)\|_{H^3}+S_2(h',t)\le C(\mu^2 t^{2\delta}+R^{-1}t^{1/2}),
$$
$$
 \|\Delta_*H'(\tau)\|_{H^3}+S_2(\Delta_* h',t)
 \le C(\mu d\, t^{2\delta}+R^{-1}d\,t^{1/2+\delta}).
$$
4. For the first line of $J$, insert the exterior cutoff from (9) on every $Q$ factor, chosen to be one where $\chi_t-1$ can be nonzero. For the second line, the terms linear in $H'$ use step 3, while all remaining terms are quadratic in small fields. Thus
$$
 \|J\|_{H^3}\le C\mu^2 t^{2\delta},\qquad
 \|\Delta_*J\|_{H^3}\le C\mu d\,t^{2\delta}.
$$
Here $R^{-1}\le\mu^2$ and $1/2>2\delta$. Now apply $P\operatorname{div}:H^3\to H^2$ and (3). Altogether
$$
 \|(Z',h',w')\|\le C_0(\|b\|_{H^3}+\mu^2),\qquad
 \|\Delta_*(Z',h',w')\|\le C_0\mu d .
$$
Time continuity in these calculations follows on compact positive-time intervals by the integrable kernel bounds used in (3), (5) and their small-time tail estimates. First take $0<\varepsilon<\min(1/2,1/(8C_0))$, then $R$ so large that $\lambda\le\varepsilon$, then $\|b\|_{H^3}\le\varepsilon/(2C_0)$. The map has a fixed point for each such real $b$.

## 7. Recovering the equation, the energy law and distinctness

At a fixed point, expand (12). Restoring the linear terms $Q\otimes Z+Z\otimes Q$ from $\mathcal L$ gives the tensor
$$
 \chi_t(Q+Z+H')^{\otimes2}-Q^{\otimes2}.
$$
Returning to physical variables gives $(\partial_t-\Delta)z=-P\operatorname{div}(F-q^{\otimes2})$. This change of variables is valid distributionally on compact positive-time intervals. The physical $L^2$ norm of $z$ is $O(t^{1/4+\delta})$ and the forcing tensor has $L^2$ norm $O(t^{-1/4})$. Heat uniqueness on $[s,t]$ and passage to $s=0$ therefore give
$$
 z=B_\infty(F-q^{\otimes2}),\qquad
 q+z=E_\infty(t)a+B_\infty F
 \tag{13}
$$
by (10). On the support of $\chi$, $\theta=1$, so (11) and (13) give the exact identity
$$
 v=E_\infty(t)a+B_\infty F+(A_R-E_\infty(t)a)+(B_T-B_\infty)F+w=U.
$$
In particular $F=\chi U^{\otimes2}$ in the chart, whence
$$
 U=A_R+B_T(\chi U^{\otimes2})+B_T((1-\chi)U^{\otimes2})
   =A_R+B_T(U^{\otimes2}).
$$
This is the original periodic mild equation. Solenoidality and zero mean follow directly. Positive-time $H^3$ continuity gives smoothness by the ordinary parabolic bootstrap (one may restart the mild equation at any positive time).

The bounds (5), (11) imply
$$
 \|U-A_R\|_2\le Ct^{1/4},\qquad
 \|\nabla(U-A_R)\|_2\le Ct^{-1/4}.
$$
The heat part is strongly continuous into $L^2$ at zero with finite integrated Dirichlet energy. The gradient bound on the correction is square integrable in time. Hence $U$ has the strong trace $a_R$ and finite energy. Pass to zero in the energy identity from a positive starting time to get energy equality. The same passage in the local identity is valid: the energy class gives $U\in L^{10/3}_{t,x}$ by interpolation, and the mean-zero pressure obtained by double periodic Riesz transforms of $U^{\otimes2}$ belongs to $L^{5/3}_{t,x}$. The cubic and pressure terms are locally integrable up to time zero, and the energy trace converges in $L^1$. Thus the solution is suitable. One may attach a standard global suitable continuation at the final smooth datum if longer weak solutions are desired.

If two periodic solutions coincide, then their compact source tensors $\chi U^{\otimes2}$ coincide. Equation (13) forces the same $z$, and $P_+Z(0)=b$ gives the same parameter. The nonzero unstable space therefore gives a continuum of distinct solutions.

For two fixed points, the first difference estimate in §6 and (5) yield $S_2(U_1-U_2,t)\lesssim t^\delta$ including the difference of the two $w$ fields. These estimates on the *inputs* only use the distance of the triples, and do not require identical terminal parameters. Scaled Sobolev embedding gives the first two bounds in (1). Also $S_2(U-A_R,t)\lesssim1$ gives a bounded $L^3$ correction. The heat part satisfies $|A_R(t,x)|\le C_R/(|x|+\sqrt t)$ in the central cell for $0<t\le1$. For $|x|\le2\sqrt t$ use scaling of the Gaussian against $1/|x|$. Else split at distance $|x|/2$ from $x$, using $2/|x|$ nearby and a Gaussian tail times $Ct^{-1/2}$ on the remainder. Noncentral images are bounded for fixed $R$ by the support gap. Cubic integration gives the logarithmic bound in (1).

Finally for period $L$, viscosity $\nu>0$ and $\kappa=16R/L$, use
$$
 u(t,x)=\nu\kappa U(\nu\kappa^2t,\kappa x),\qquad 0<t\le1/(\nu\kappa^2).
$$
This preserves the claimed properties with changed constants. This completes the proposed transfer proof.

## 8. Dense initial data and prescribed smooth backgrounds

**Corollary.** For any fixed period $L$ and viscosity $\nu>0$, such common initial data are dense in the mean-zero solenoidal $L^2$ space. In fact we may take any smooth mean-zero solenoidal field $g$ and add a localized perturbation of arbitrarily small $L^2$ norm. The conclusion also holds in $L^p$, $1\le p<3$, with the corresponding notion of density. All assertions refer to the local positive-time interval given by the construction. Its length need not be uniform.

Here are the changes to the proof, including the distinction between the two spatial scales. Keep $R$ fixed and large and work on a torus of side $D\ge16R$, with $\kappa=D/L$. Add to $a_R$ the field
$$
 g_D(x)=(\nu\kappa)^{-1}g(x/\kappa).
$$
Replace $A_R$ everywhere by $E_T(t)(a_R+g_D)$. Keep the original $H_0$ computed with $a_R$ alone and add **separately** $H_g=\theta E_T(t)g_D$ to $v$ and its scaled version to $H'$ in (12). This preserves the chart identity. There is no $S_2$ smallness requirement on $H_g$.

All constants in (4)–(7) are uniform for $D\ge16R$, by the same Schur estimates. For clarity, the bounds (8) on the original data also remain uniform. In variables scaled by $R$ the image spacing is at least 16 and unit-ball $L^1$ norms are uniformly bounded. For the exterior $L^4$ bound one cannot use the larger cell volume. Instead, separate $a_R$ into a part supported on $B_{4R/5}$ with $L^1$ norm $O(R^2)$ and a remainder supported outside $B_{7R/10}$ with $L^4$ norm $O(R^{-1/4})$. The latter gives the desired estimate by the $L^1$ derivative bounds for the heat kernel. For the first part, the kernel at periodic distances at least $R/10$ has $L^4$ norm, after $j$ derivatives, bounded by
$$
 C t^{-9/8-j/2}e^{-cR^2/t}.
$$
Indeed the restricted $L^1$ and $L^\infty$ bounds follow by Gaussian integration and summing the separated images respectively, and one interpolates. After multiplication by $R^2t^{1/8+j/2}$ this is bounded by $C R^{-1/4} t^{1/8}$. Derivatives falling on $\zeta$ only improve the estimate. This proves uniformity of the original bounds.

By heat contraction and the derivative kernel bounds,
$$
 S_4(E_T(t)g_D,t)+S_4(H_g,t)
 \le C\nu^{-1}\kappa^{-1/4}\|g\|_{L^4(\mathbb T_L)}t^{1/8}.
$$
Take $D$ so large that this is at most $\lambda^2 t^{2\delta}$. In step 3 of §6 retain the stated $H^3$ estimate for the original correction only. In step 4 include the extra scaled term in $W^{3,4}$ with the last bound, and use the mixed product rule of §3. It is independent of the input triple. Thus the same bounds for $J$ and its differences hold, after at most a fixed enlargement of the constants. All remaining steps, including injection of the parameter and the difference bound in (1), are unchanged. The heat evolution of the new smooth term is bounded for each fixed box.

Scaling back gives initial datum $g+\nu\kappa a_R(\kappa x)$, with the localized part interpreted in the central chart of the larger torus before scaling. Its perturbation norm is
$$
 \nu\kappa^{1-3/p}\|a_R\|_{L^p(\mathbb R^3)}\longrightarrow0\qquad (1\le p<3).
$$
Here $a_R$ in the last norm denotes its compact representative. Smooth solenoidal fields are dense in the indicated periodic spaces by heat regularization. The time furnished is $1/(\nu\kappa^2)$, and the perturbation is singular for every member of the sequence. In particular this conclusion does not assert instability in the smooth topology.

## Scope

The initial singularity is essential to this argument. The proof concerns the torus, with no walls, and does not prove a no-slip analogue or resolve global smooth regularity. The new parts to check are the coupled map, its uniform bounds and its reconstruction. The separate [statistical consequences](statistics.md) use the difference estimate, not a claim of nonuniqueness from smooth data.
