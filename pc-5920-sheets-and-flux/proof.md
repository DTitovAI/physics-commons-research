# An inverse-square sheet contribution and a compulsory bulk overlap in reduced MHD

Denis Titov · Independent researcher · Partial result for [PC-5920](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5920)

## 1. The distinction tested here

A magnetic excess in intense sheets and a cascade of energy need not be carried by the same events. The theorem below extracts a signed inverse-square contribution from an increment threshold in a rough background. In the presence of nonzero inertial flux, the remaining increments must have an **unsigned** two-family overlap larger in order than the sheet signal. Thus explaining the whole inverse-square law by sheets requires a separate cancellation in the bulk. The test uses no fitted spectral exponent and no identification of the surfaces by the observer.

We use reduced MHD on a three-dimensional periodic box of volume $V$. The two-component velocities $u,b$ are perpendicular to the guide axis. Write $z^\pm=u\pm b$, solenoidal in the perpendicular plane, and use the spectrum convention $\int E_u=\langle |u|^2\rangle$ (divide energies and the final spectral coefficients by two in a half-energy convention). Averages include uniform position and the ensemble. Take stationary homogeneous statistics, including the balanced case $\langle |z^+|^2\rangle=\langle |z^-|^2\rangle$. No perpendicular isotropy is required. 

For a unit direction $e$ uniform in the perpendicular circle and a separation $r$, write
$$
 X=\delta_{re}z^+,\quad Y=\delta_{re}z^-,\quad
 A=\max(|X|,|Y|),\qquad D(r)=\mathbb E[X\cdot Y].
$$
Here $\delta$ is terminal minus initial and $\mathbb E$ includes $e$. In particular $D$ is exactly the velocity increment variance minus the magnetic one. The signed perpendicular radial spectrum is a measure $\mathcal R$ with the same convention, so
$$
 D(r)=2\int(1-J_0(kr))\,d\mathcal R(k).
 \tag{1}
$$
The angular integral of a Fourier mode is the Bessel function $J_0$. Let $w$ be any smooth compactly supported weight on $(0,\infty)$. Put $\phi(y)=(2\pi)^{-2}\int_{\mathbb R^2}e^{iy\cdot q}w(|q|)\,dq$. Then
$$
 R_K(w)=\int w(k/K)\,d\mathcal R(k)
       =-\tfrac12\int_{\mathbb R^2}\phi(y)D(|y|/K)\,dy.
 \tag{2}
$$
This follows by Fourier inversion and $\int\phi=0$. This smooth shell definition also covers discrete spectra.

## 2. Hypotheses and observable

We give sufficient hypotheses on an inertial-limit random field. Section 6 gives a stability criterion for a joint vanishing-thickness and growing-wavenumber limit.

1. At the sampling time there are finitely many disjoint two-sided compact $C^2$ sheets $\Sigma$ without boundary, with uniform tubular radius, area bound and separation. Use a unit normal $n$ and its horizontal projection $n_\perp$. The bounded fields have traces on either side, with a uniform one-sided modulus tending to zero near the sheet, including along it. The jumps satisfy $n_\perp\cdot[z^\pm]=0$, as follows also from solenoidality with these traces. The fields can be rough in the bulk. Deterministic uniform bounds suffice throughout.
2. Write $C_r$ for a segment meeting a sheet, $B_r$ for its complement. For some $q>3$, $0<\gamma<q-3$, assume
$$
 \mathbb E[\mathbf1_{B_r} A^q]\le H r^{1+\gamma},\qquad 0<r<r_0 .
 \tag{3}
$$
For example a bulk increment bound $A\le H_0 r^{1/4}$ off crossings permits $q=6,\gamma=1/2$. Only the moment condition is needed. No sign or cross-correlation condition is imposed here.
3. Only for the cascade conclusions, assume a nonzero circular third-order flux, for example
$$
 \mathbb E[(Y\cdot e)|X|^2]=-2\epsilon_+r+o(r),\qquad\epsilon_+>0 .
 \tag{4}
$$
The two labels can be interchanged. The third-order law is a physical input to this part. We make no existence assertion for a forced turbulent ensemble satisfying all the hypotheses.

Use a fixed Lipschitz function $0\le l\le1$ equal to zero up to 1 and to one from 2 on. Fix $0<\alpha<\gamma/(q-2)$ and set $L_r=l(A/r^\alpha)$. Define $D_>(r)=\mathbb E[L_r X\cdot Y]$ and $R_{K,>}$ by (2) with $D_>$ in place of $D$. Use $D_<=D-D_>$ and $R_{K,<}=R_K-R_{K,>}$ for the complementary weights. These two parts are signed statistics of increments. Separate positive spectral measures for them are neither assumed nor needed.

**Theorem.** With
$$
 J=\mathbb E_{\rm fields}\frac1V\int_\Sigma
     |n_\perp|[z^+]\cdot[z^-]\,dS
   =\mathbb E_{\rm fields}\frac1V\int_\Sigma
     |n_\perp|(|[u]|^2-|[b]|^2)\,dS
$$
one has
$$
 \frac{D_>(r)}r\longrightarrow\frac2\pi J,\qquad
 K R_{K,>}(w)\longrightarrow\frac{J}{\pi}
                         \int_0^\infty\frac{w(s)}{s^2}\,ds .
 \tag{5}
$$
The large-increment contribution to **each** circular third-order flux is $o(r)$. Under (4), the complementary overlap
$$
 M_<(r)=\mathbb E[(1-L_r)|X|\,|Y|]
 \ \ge\ c\,r^{1-\gamma/(q-3)}
 \tag{6}
$$
for all sufficiently small $r$, with $c>0$. This lower bound and (5) concern different statistics of the same increments.

In particular, if the limit $\lim_{r\downarrow0}D(r)/r$ is finite then
$$
 \frac{|D_<(r)|}{M_<(r)}=O(r^{\gamma/(q-3)}).
 \tag{7}
$$
If that limit is exactly $2J/\pi$, the bound in (7) is little-oh. The latter limit follows, for example, if the **absolute** bulk dot product satisfies $\mathbb E[(1-L_r)|X\cdot Y|]=o(r)$. Under this sufficient alignment condition (5) holds for the full residual in every smooth shell. A negative $J$ then gives a nonzero magnetic excess with the inverse-square coefficient. Another sufficient test is cancellation of conditional signs as in Section 5.

A finite physical-space limit in (7) holds for a tail density $E_{\rm res}(k)=c_0 k^{-2}+o(k^{-2})$ with locally finite energy. Indeed (1) gives $D(r)/r\to2c_0$ by rescaling, since $\int_0^\infty(1-J_0(s))s^{-2}ds=1$. This integral follows by angular averaging of $\int_0^\infty(1-\cos(bs))s^{-2}ds=\pi|b|/2$ (integrate by parts and exponentially damp the sine integral). A shell law for signed spectra alone is not used as a Tauberian premise.

## 3. Measuring a jump by a short segment

For fixed $e$ the leading contribution from a crossing to a continuous homogeneous polynomial $P_e(X,Y)$ of degree two or three is
$$
 \frac rV\int_\Sigma |e\cdot n_\perp|\,
 P_e(\operatorname{sgn}(e\cdot n_\perp)[z^+],
     \operatorname{sgn}(e\cdot n_\perp)[z^-])\,dS+o(r).
 \tag{8}
$$
For detail write the start point as $p+r s n(p)$ with $p\in\Sigma$, $|s|\le1$. The Jacobian is $r(1+O(r))$ against $ds\,dS$. The signed distance along the segment divided by $r$ is $s+t e\cdot n_\perp(p)+O(r)$ uniformly for $0\le t\le1$. Except on a null set in $s$, the limiting crossing condition says $s$ lies between zero and $-e\cdot n_\perp(p)$. The traces give the signed jumps there. Tangencies and multiple crossings do not alter this limit since the interval collapses at zero normal projection. Bounded convergence also applies with $L_r$ inserted, as the cutoff tends to one wherever the jump pair is nonzero and the polynomial vanishes at the zero pair. The same argument gives a bound $O(r)$ for the crossing probability.

For the dot product the average of $|e\cdot n_\perp|$ is $2|n_\perp|/\pi$. For $P_e=(Y\cdot e)|X|^2$ the averaged integrand in (8) is $\frac12(n_\perp\cdot[z^-])|[z^+]|^2=0$ by incompressibility. This cancellation uses the direction sign in the cubic term. Without angular averaging a single direction need not give zero. For $j=2,3$ the off-crossing contribution to the large-increment statistic is bounded in absolute value by
$$
 \mathbb E[\mathbf1_{B_r}L_r A^j]\le H r^{1+\gamma-\alpha(q-j)}=o(r).
$$
This proves the increment assertions, also showing that $D_<(r)$ differs from the uncut non-crossing dot product by $o(r)$.

For the shell formula use $|D_>(r)|\lesssim r$ for small $r$ and boundedness for larger $r$. Thus $K|D_>(|y|/K)|\lesssim |y|$ and the Schwartz kernel permits passage to the limit. To see the constant, for any fixed unit vector $e$,
$$
 \int\phi(y)|e\cdot y|\,dy
 =\frac2\pi\int_0^\infty
       \frac{\int\phi(y)(1-\cos(se\cdot y))\,dy}{s^2}\,ds
 =-\frac2\pi\int_0^\infty w(s)s^{-2}\,ds .
$$
Averaging in $e$ evaluates $\int \phi(y)|y|\,dy$. This proves (5), including the sign. For the full residual the same proof works whenever $D_<(r)=o(r)$.

## 4. A lower bound that survives cancellation

For orientation, in a stationary homogeneous RMHD law the two-point balance with differentiable forcing and sufficient regularity at finite viscosity takes the form
$$
 \nabla_{\ell,\perp}\cdot\langle\delta_\ell z^-|\delta_\ell z^+|^2\rangle
 =-4\epsilon_+ + 2\nu\Delta_{\ell,\perp}\langle|\delta_\ell z^+|^2\rangle
                 +2\langle\delta_\ell z^+\cdot\delta_\ell f^+\rangle
$$
for equal perpendicular diffusivities, $\epsilon_+=\nu\langle|\nabla_\perp z^+|^2\rangle$. Here the forcing is regular in time. Subtract the two Elsasser equations for $z^+$ at the two points and multiply by $2\delta_\ell z^+$. Transport contributes the separation divergence by homogeneity and solenoidality. Common guide translation and pressure terms average to zero. Integration by parts in each point gives the two equal dissipation terms and the separation Laplacian. Integrating over a perpendicular disk and dividing by its circumference gives (4) if the last two terms are negligible after disk averaging and the dissipation tends to $\epsilon_+>0$. No passage to that limit is inferred from balance alone.

By (8) the unweighted crossing part of the signed third moment is $o(r)$. Consequently for small $r$
$$
 \epsilon_+ r\le\mathbb E[\mathbf1_{B_r}|X||Y| A].
$$
Write $M_B=\mathbb E[\mathbf1_{B_r}|X||Y|]$. Hölder with the measure $\mathbf1_{B_r}|X||Y|\,d\mathbb P$ yields
$$
 (\epsilon_+ r)^{q-2}
 \le M_B^{q-3}\mathbb E[\mathbf1_{B_r}|X||Y| A^{q-2}]
 \le M_B^{q-3} H r^{1+\gamma}.
$$
The cutoff removes only $o(r)$ from $M_B$, which proves (6), then (7). For $q=6,\gamma=1/2$ the bound is $M_<\gtrsim r^{5/6}$ and a finite inverse-square coefficient forces at least $O(r^{1/6})$ suppression in the normalized signed statistic. If a stronger pointwise off-crossing bound $A\le C r^h$ holds, the same third-moment inequality directly gives $M_<\gtrsim r^{1-h}$, provided the cutoff still removes $o(r)$.

## 5. What would suffice to select a branch?

Let $\mathcal G_r$ record $e$, the two magnitudes and any desired unsigned event labels. Set $c_r=X\cdot Y/(|X||Y|)$, zero when either vanishes, and $b_r=\mathbb E[c_r\mid\mathcal G_r]$. Then
$$
 |D_<(r)|\le \mathbb E[(1-L_r)|X||Y|\,|b_r|].
 \tag{9}
$$
For example suppose the sum of increment variances is $O(r^p)$ for $0<p<1$. If $\|b_r\|_\infty=o(r^{1-p})$ on the retained events, (9) gives $D_<=o(r)$ by $2|X||Y|\le |X|^2+|Y|^2$. This controls sign cancellation in magnitude bins and allows large individual dot products. One may discard bins costing $o(r)$ in weighted absolute dot product. For $p=1/2$ and $2/3$ the sufficient rates are respectively $o(r^{1/2})$ and $o(r^{1/3})$. The condition is sufficient only. It does not follow from zero net cross-helicity.

There is a complementary test. If $M_<(r)\sim m r^p$ and $D_<(r)/M_<(r)\to b\ne0$ with $0<p<1$, then $D(r)\sim bm r^p$ and
$$
 K^p R_K(w)\to \frac{bm}{2 I_p}\int_0^\infty w(s)s^{-1-p}ds,\qquad
 I_p=\int_0^\infty (1-J_0(s))s^{-1-p}ds\in(0,\infty).
$$
Use $I_p|y|^p=\int_0^\infty(1-J_0(s|y|))s^{-1-p}ds$ in (2) exactly as for (5). Thus the bulk can dominate, even for negative $J$. A transient or a faster decay is also possible at the level of this test if the bulk cancels the sheet term. [Exact controls](controls.md) illustrate all three options when the flux requirement is dropped.

### Which ideal jumps count?

Suppose in addition the moving sheet has normal speed $s_n$ and strong one-sided traces permitting the ideal RMHD jump relations, including for pressure. Let $u_n,b_n$ denote the common horizontal normal components and $B_n=B_0 n_3+b_n$. The horizontal conservation laws give
$$
 (u_n-s_n)[u]-B_n[b]+n_\perp[P]=0,\qquad
 (u_n-s_n)[b]-B_n[u]=0.
$$
These follow by integrating through the interface, with the guide term included in the normal magnetic flux. Dotting with $n_\perp$ gives $n_\perp[P]=0$ also in the case $n_\perp=0$. At $B_n\ne0$ a nontrivial jump has $u_n-s_n=\pm B_n$ and $[u]=\pm[b]$. It contributes zero to $J$. A nonzero summand therefore requires $B_n=0$ and $u_n=s_n$. Even there the coefficient depends on the jump magnitudes. This refinement is separate from the angular cancellation in (8), which requires only incompressibility.

## 6. Stability in a moving range of scales

Consider uniformly bounded fields at increasing Reynolds numbers coupled at the sampling time to the preceding limit, with summed mean $L^1$ error $\eta_j$ in $z^\pm$. At $K_j\to\infty$ inside the inertial range assume $K_j\eta_j\to0$. Then (5) holds for the approximants at $r_j=1/K_j$ and for their threshold shell functional at $K_j$. The same stability applies to the total shell law when proved above, to the cubic cancellation, and to (6) if the nonzero flux law holds at $r_j$.

Indeed on a bounded set the degree-two and degree-three functions used above, multiplied by $l(A/r^\alpha)$ or its complement, are Lipschitz in $(X,Y)$ with constant independent of $r$. The derivative of the cutoff costs $O(r^{-\alpha})$ only where $A\le 2r^\alpha$, there offset by the at least quadratic factors. The same holds for the product of the magnitudes. By homogeneity the errors are $O(\eta_j)$ uniformly in separation, including after integration against $|\phi|$. Thus they are $o(1/K_j)$. For example changing bounded profiles only within tubes of relative volume $o(1/K_j)$ has this cost. A general high-Reynolds-number sequence need not admit such a coupling. The limit statements are conditional, with no numerical estimate of the physical cutoff assumed.

## 7. Scope

Equations (5) and (6) separate two effects without taking an absolute value of the signed spectrum inside the proof. The contribution in (5) has the exact inverse-square coefficient in smooth shell averages. Determining the bulk sign cancellation from the stationary driven equations, proving the geometric and moment hypotheses there, and passing to pointwise unsigned spectral asymptotics remain open. The exact shear examples are tests of identifiability only. They do not resolve the alternatives for strong turbulence.
