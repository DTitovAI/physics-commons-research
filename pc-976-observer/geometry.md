# Fixing the mean, choosing a budget and testing the limits

This note combines the [threshold theorem](proof.md) with the [spherical calibration](round.md). A finite reference and the domain of optimization are part of the prescription. A mathematical choice of domain does not settle which measurement an experiment would favor.

## 1. An intrinsic gradient budget

Changing the starting frame by a smooth rapidity $b$ replaces $Z$ by $Z+db$. Solve
$$
 \Delta_\gamma f_0=-\operatorname{div}_\gamma Z,\qquad
 \int f_0\,dA_\gamma=0,\qquad Z_c=Z+df_0 .
$$
This fixes an invariant co-closed one-form including any harmonic part. The frame is fixed up to a constant boost. For a prescribed constant choice in this gauge and a further mean-zero $f$,
$$
 \|Z_c+df\|_2^2=\|Z_c\|_2^2+\|df\|_2^2.
 \tag{G1}
$$
This follows by integration by parts and holds in $H^1$. Thus the critical integral measures exactly the excess of the squared normal connection over its least possible value. In dimension two this integral of a squared one-form is unchanged by conformal scaling. The mean condition uses the actual area measure.

One possible convention for a fixed $\tau>0$ is
$$
 \|Z_{\rm measured}\|_2^2\le (1+\tau^2)\|Z_c\|_2^2,\qquad
 B=\tau\|Z_c\|_2. \tag{G2}
$$
For $\tau=1$ the allowed excess is at most the irreducible part. This identifies the size with surface data, while the fraction remains a choice. On surfaces with $Z_c=0$ the class consists of the reference alone. The [fixed-budget theorem](proof.md) does not require (G2). One may use a positive external budget there, losing the automatic spherical check.

For a given measurement one can minimize energy and then minimize mass over its minimizers by weak compactness. This gives a definite pair of numbers in one and the same state of observation, even if more than one field realizes them. With the two eigenvalues determined by $E$ and $m$, the momentum magnitude is fixed. For a vector, specify reference axes and a direction rule, or keep the set of minimizing vectors. Two independent infima need not be jointly realized. The asymptotic test below controls all choices when using the original polar identification. Smooth realization of an exact minimum is left open.

The constraint can have real effect. Start on the time-symmetric round cap with $k=1/2$ in a static product with a positively curved round spatial three-sphere. Perturb only the mixed normal-tangential part of the initial $K$ at the boundary by a small nonzero multiple of $*dY$ for a smooth nonconstant real function $Y$. Extend smoothly in a collar with a cutoff and prescribe the first time derivative of the spatial metric as $2K$ in Gaussian time there. Strict dominance on the compact initial cap persists by smooth smallness, and both initial readings stay positive by continuity. Here $Z_c$ is nonzero. Increasing the finite parameter $\tau$ permits strictly smaller values than the reference by the concentration theorem, yet all minima are positive for each finite $\tau$. No claim of a strict improvement for each particular small budget is needed.

## 2. The constant in the reference

Use [the balanced prescription, §2](spherical-geometry.md) after the co-closed step. Explicitly form $X=R g^{-1}(h+K_T)$ and $Y=R g^{-1}(h-K_T)$, half traces $x,y$, trace-free parts $X_0,Y_0$. Put
$$
 W=\frac{(1-xy)^2}{1+(1-xy)^2+y^2|X_0|^2+x^2|Y_0|^2},\quad
 A_X=\int (x^2/2+W|X_0|^2/4)\,dA_\gamma,\quad
 A_Y=\int (y^2/2+W|Y_0|^2/4)\,dA_\gamma .
$$
$W$ is invariant and positive where either trace vanishes. The two integrals scale as $e^{2b},e^{-2b}$ under the residual constant change $b$. If both are positive use $c=\log(A_Y/A_X)/4$. This choice is finite even for expansions changing sign. The resulting frame is independent of the initial smooth frame.

There are two distinct ways to treat degenerate data.

* To preserve the continuity statement of the previous work, retain $Z_c$ and set both tensors to zero if either vanishes identically. With just one zero tensor these are limiting data. The threshold theorem applied to them gives minima on their own orbit. It does not realize that limit by a finite observer on the original orbit.
* When a finite reference is required, one can instead impose $A_X=1$ when only $A_X>0$, and $A_Y=1$ in the converse case, using the constant rapidities $-(\log A_X)/2$ and $(\log A_Y)/2$. These prescriptions transform by $-b$ and so cancel the starting boost. The choice of the positive normalization is conventional and this branch need not be continuous across the change of type. If both tensors vanish, no constant boost can be distinguished from these data. All constant choices give identical forms and identical measured scalar sets, including after any further given $f$, since only $Z_c+df$ remains. A physical frame there still needs external information. This is consistent with the obstruction in [#13531, O4](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/observers.md).

All finite choices are covered by the theorem, including on strong-field surfaces. For the conditional filling statement of [the zero test](rigidity.md) use actual finite data and the induced lift. The coefficient estimates in that note are made in the slice frame.

On symmetric round data in a symmetry frame $h=kg/R$, $K_T=bg/R$, $Z=0$, the co-closed step recovers that frame up to a constant. Then (G2) forces $f=0$. The calibrated answer for $k^2-b^2\le1$ is therefore
$$
 \mathbf P=0,\qquad E=m=\frac R2(1+b^2-k^2)
$$
under either convention, including a one-sided null case. The constant ambiguity preserves $k^2-b^2$. This uses the complete round calculation of the earlier calibration, including the inward branch. It is not a statement about arbitrary angular boosts on these spheres.

## 3. Uniform comparison at infinity

Use the two smooth aligned families and flux identification in [#13531, §6](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md), with the same decay assumptions as [the calibration, §4](spherical-geometry.md). Specifically these are coordinate spheres with $g_{\rm bulk}-g_{\rm Euclidean}=O_2(r^{-1})$, $K=O_1(r^{-2})$ and convergent ADM fluxes, or Bondi area cuts in the cited convention with angular metric $r^2(\omega+C/r+O(r^{-2}))$, lapse factor $U=1+O(r^{-2})$, $V=1-2m_B/r+O(r^{-2})$, shift $W=w_B/r^2+O(r^{-3})$ including the stated two angular derivatives and one scaled radial derivative.

In the initial aligned frame, writing $\epsilon=1/r$, $R=r+O(1)$, the sphere metric $\gamma$ differs from $\omega$ by $O(\epsilon)$ in $C^1$. Both half traces differ from one and $Z$ from zero by $O(\epsilon)$ uniformly. The co-closed change is $O(\epsilon)$ in $H^1$ and sup norm by the elliptic divergence estimate in $W^{1,q}$ for any fixed $q>2$. Since $W|Y_0|^2\le(1-xy)^2/x^2$ and likewise for $X_0$, the balancing constant is also $O(\epsilon)$, without smallness of the full shear. Under (G2) every further mean-zero rapidity has $H^1$ norm $O(\epsilon)$ for fixed $\tau$. Thus the **total** change $h_*$ from the aligned frame has $H^1$ norm $O(\epsilon)$. All exponential estimates of the threshold theorem apply uniformly on this family, allowing the small mean. Set $G=G_{h_*}$.

In the usual unitary spin and density identification put $T=RF$ in the initial frame and $T_0=D_\omega-I$. Then $T-T_0=O(\epsilon):W^{1,3/2}\to L^{3/2}$ and the same bound holds from $H^1$ to $L^2$. For smooth $h_*$,
$$
 (z-T_{h_*})^{-1}=G(zG^2-T)^{-1}G . \tag{G3}
$$
On small fixed circles about $0$ and $-2$, the middle inverse is uniformly bounded from $L^{3/2}$ to $W^{1,3/2}$ by the round inverse and a Neumann series. Indeed $G^2-I=O(\epsilon)$ in $L^3$ and $W^{1,3/2}$ embeds into $L^3$. Using $G-I=O(\epsilon)$ in $L^6$ on the two outer factors, the full resolvent differs from the round one by $O(\epsilon)$ on $L^2$. Consequently both cluster projections and first moments are $O(\epsilon)$ close, and both ranks are two. The same estimates along the path from zero boost keep the slots fixed. In the initial frame they follow from the round model. Thus $s=1+O(\epsilon)$ and the pair at zero is closest in modulus.

The residual cap is inactive on this pair by Clifford contraction and singular-value min-max. If both signed levels are positive, the order by modulus agrees. If just one is positive it is bounded by the larger modulus. Negative levels already obey the cap. For the polar reference axes of the original paper, if $M_t$ uses the earlier readings at this observer, the calibrated matrix is
$$
 M_q=sM_t-M_t^2/(2R)=M_t+O(R\epsilon^2).
$$
To compare $M_t$ in the original physical axes, one may first take the transported Cartesian trials $U$ from the round model by the metric and density identification. They satisfy $TU=O(\epsilon)$ in $L^\infty$. They differ from the original aligned reference trials by $O(\epsilon)$ in $H^1$ under the stated hypothesis of (6) there, which changes the compressed matrix by at most $O(R\epsilon^2)$ since the cluster norm is $O(\epsilon)$ and the projected polar isometries differ by $O(\epsilon)$. After the boost the projected trials still differ by $O(\epsilon)$ in $L^2$ by the $L^6$ bound on $G$ and Sobolev embedding. Use $GU$ as boosted trials. Their Gram matrix is $I+O(\epsilon)$ in normalized products and
$$
 T_{h_*}GU=G^{-1}TU=O(\epsilon)\quad\text{in }L^2 .
$$
The component off the retained pair is $O(\epsilon)$ by the spectral gap. Its contribution to the form is $O(\epsilon^2)$ by Cauchy–Schwarz and spectral orthogonality. Polar normalization costs the same order. Before these corrections the form is exactly $U^\dagger T U$ by (1). This proves the comparison with the initial aligned matrix up to $O(R\epsilon^2)=O(1/r)$, uniformly in the budget. In this paragraph daggers on trial frames mean integrated normalized pairings.

For weak observers take smooth approximants, using (G3) and the weight convergence of §2 of the threshold theorem for the cluster projections, first moments and trial Gram matrices. These limits define the same compression independently of approximation, and are consistent with the scalar extension. Thus the earlier ADM and Bondi–Sachs limits on the indicated families persist, also for any selected sequence of actual minimizers in (G2). This is a comparison with the earlier flux theorem, not a separate verification of general asymptotic hypotheses.

## 4. Marginal stability

At the double marginal round point take the same $C^6$ input perturbations of size $\delta$ as in the [earlier quadratic estimate, §3](spherical-geometry.md). For this statement take the continuous balanced data convention, including its limiting branch. The balanced tensors and the co-closed connection are $O(\delta)$ in sup norm by that estimate. Equation (G2) permits further $H^1$ changes $f=O(\delta)$. Now $T_0=D_\omega$. Use (G3) on small circles around $\pm1$ and throughout a compact interval separating the two clusters away from these circles. The same perturbation argument excludes any intervening spectrum. Both pairs shift by $O(\delta)$. Contraction gives $v_j\ge1-O(\delta)$, sufficient since $u_j=1+O(\delta)$ and $\min(u_j,v_j)\le x_j\le u_j$.

The two trace sums still have difference $4+O(\delta^2)$. For precision, expand (G3) around the round model, using $G=I-f\Gamma/2+O_{L^6}(\delta^2)$ and $G^2=I-f\Gamma+O_{L^3}(\delta^2)$ by (5). The Neumann series gives an $L^2$ operator remainder of order $\delta^2$. Take the first moments on the circles and compress via projected round pairs and their polar isometries, so traces are finite-dimensional. The part with no $f$ is the earlier cancellation for area-normalized metrics and multiplicative perturbations. At a scalar round block of eigenvalue $\lambda=\pm1$ the added first-order trace is $\lambda\,\operatorname{tr}(P_\lambda f\Gamma P_\lambda)$, either by differentiation for smooth $f$ or the resolvent expansion followed by density. Each Killing spinor pair is pointwise unitary in area-average normalization. The trace therefore vanishes by $\operatorname{tr}\Gamma=0$. Formula (2) gives
$$
 \|M_q/R-I/2\|=O(\delta^2)
$$
uniformly, including at the minimum. At a single vanishing null form on the round model, the continuous reduced forms are $O(\sqrt\delta)$ by [the former audit, §B](audit.md). Use the same argument at that scale to obtain $O(\delta)$. The old round paths proving sharpness have $Z_c=0$ and are unchanged. These orders are not claimed for the optional finite normalization of a single surviving tensor.

## 5. What remains free

The example in [the calibration audit, §C](audit.md) uses time-symmetric data with $Z=0$ and $u>v>0$, $u+v>2s$. On these data $X$ and $Y$ agree, balancing does nothing, and (G2) leaves only that reference. Replacing $w$ in (2) by $\beta w$ for $0<\beta\le1$ preserves the tests proved here, yet the value varies strictly with $\beta$ on the example because $dw/(d+w)$ increases in $w$. Thus neither the threshold nor this geometric budget uniquely singles out the calibrated response. The physical choice of the budget fraction, the interpolation and the axes is a separate question.
