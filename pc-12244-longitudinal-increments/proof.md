# Longitudinal increments that are necessary for Eulerian instability

## 1. Question, hypotheses and result

[PC-12244](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12244) asks for the large-Reynolds behavior of the largest Eulerian norm growth exponent in Kolmogorov units. Here is a **partial result**. It gives explicit obstructions to a proposed growth, including a test requiring only the reference velocity. It does not prove eventual crossing of one or the actual scaling exponent.

Use smooth incompressible Navier–Stokes trajectories in a periodic box in three dimensions, or exactly projected Fourier Galerkin trajectories with the same projection in their tangent dynamics. Use periodic extension for increments. Spatial brackets and bars are normalized volume and time averages respectively. Fix positive viscosity $\nu$ and mean dissipation $\epsilon$ and put
$$
\tau=(\nu/\epsilon)^{1/2},\qquad \eta^2=\nu\tau,\qquad u_\eta=\eta/\tau.
$$
The estimates hold with these fixed units on each interval, including when $\epsilon$ is the stationary mean. No existence or smoothness assertion about arbitrary 3D solutions is required.

For a nonzero velocity tangent $v$ set $w=v/\|v\|_2$, $G=\langle|\nabla w|^2\rangle$, $X=\eta^2\overline G$ and
$$
\Lambda=\tau\left[T^{-1}\log\frac{\|v(T)\|_2}{\|v(0)\|_2}-\overline b\right],
\qquad b=\langle w\cdot DF(u)w\rangle.
$$
For common prescribed forcing $b=0$. Retain $b$ for differentiable state feedback. The exponent concerns the norm, not its square or a moment averaged before taking logarithms.

At each space-time center $x,t$ measure just the longitudinal component, using uniform directions $n$ on the unit sphere and the normalized radial law of the ball of radius $R=\rho\eta$,
$$
\ell(s,n)=n\cdot[u(x+sRn,t)-u(x,t)],\quad
L_R^2(x,t)=\int_0^1 3s^2 {\mathbb E}_n\,\ell(s,n)^2\,ds .
$$
Define $V_R=L_R^2/u_\eta^2$ and
$$
D_R^2=\overline{\langle |w|^2 V_R\rangle},\qquad
d_R^2=\overline{\|V_R\|_\infty}.
$$

**Proposition.** With $A=60/7,\ B=25/7$, at every radius,
$$
\Lambda\le D_R\sqrt{A/\rho^2+BX}-X
       \le d_R\sqrt{A/\rho^2+BX}-X. \tag{1}
$$
In particular, for any target $g>0$,
$$
R_g=\eta\sqrt{24/(5g)},\qquad
\Lambda\ge g \ \Longrightarrow\
d_{R_g}^2\ge D_{R_g}^2\ge
\frac{1}{B}\left(2g+\frac{X^2}{g/2+X}\right)\ge\frac{14g}{25}. \tag{2}
$$
For crossing one the tested radius is about $2.19\eta$ and the required root mean square of the spatial maximum of $L_R$ is at least $0.7483\,u_\eta$. The supremum is inside the time average. An ordinary center-averaged structure function cannot replace it in this test. A second test below reduces sensitivity to very small intense regions.

## 2. Two exact reconstructions from the same scalar field

Write $S$ for the symmetrized gradient. Pairing the linearized equation with the normalized tangent gives
$$
\frac d{dt}\log\|v\|_2=-\langle w\cdot S(u)w\rangle-\nu G+b.
$$
Pressure and transport vanish by periodicity and incompressibility. Orthogonal projection drops out in the pairing. Let $B_r$ denote the normalized ball kernel and $H_r(y)=15(r^2-|y|^2)_+/(8\pi r^5)$. Both have integral one. At distance $r$ write $\ell_r=n\cdot[u(x+rn)-u(x)]$,
$$
M(r)={\mathbb E}_n[n\ell_r],\qquad Q(r)={\mathbb E}_n[n\otimes n\,\ell_r].
$$
Flux conservation gives $\operatorname{tr}Q=0$. Applying the divergence theorem on the ball to $y_i[u(x+y)-u(x)]$ and $y_i y_j[u(x+y)-u(x)]$ gives
$$
B_r*u-u=3M(r),\qquad S(H_r*u)=\frac{15}{2r}Q(r).
$$
Indeed the second flux is $4\pi r^4 Q_{ij}$ and equals the integral of $y_i u_j+y_j u_i$ over the ball. Differentiating the convolution and symmetrizing multiplies this integral by $15/(8\pi r^5)$. There is no boundary term from $H_r$.

Use the average $U=\int_0^1 6s^5 H_{sR}*u\,ds$. Since $H_r=\int_0^1 5t^4 B_{tr}\,dt$, changing radial variables gives
$$
S(U)=\frac{45}{R}\int_0^1 s^4 Q(sR)\,ds,\qquad
u-U=-90\int_0^1s^4(1-s)M(sR)\,ds .
$$
The second identity uses the mixed radial density $30s^4(1-s)$, of integral one.

## 3. Orthogonality and viscosity

Integration by parts moves the derivative of $u-U$ onto the tangent. Put $z=(w\cdot\nabla)w$. Production is the spatial average of
$$
-w\cdot S(U)w+(u-U)\cdot z
 =-\int_0^1{\mathbb E}_n\left[\ell(s,n)\left\{
 \frac{45s^4}{R}[(w\cdot n)^2-|w|^2/3]+90s^4(1-s)n\cdot z
 \right\}\right]\,ds .
$$
The two angular tests are orthogonal by parity even when the flow is anisotropic. Their angular mean squares before radial weights are $4|w|^4/45$ and $|z|^2/3$. Cauchy–Schwarz with measure $3s^2ds\,dn/(4\pi)$ bounds the magnitude by
$$
L_R\sqrt{A |w|^4/R^2+B|z|^2},\qquad
A=\frac{45^2}{3}\frac4{45}\int_0^1 s^6 ds,\quad
B=\frac{90^2}{9}\int_0^1s^6(1-s)^2 ds.
$$
Use $|z|\le |w||\nabla w|$, Cauchy–Schwarz over space-time, and $\langle |w|^2\rangle=1$. Multiplication by $\tau$ gives (1), since $\tau u_\eta=\eta$. At $R_g$, $A/\rho^2=Bg/2$, and $(g+X)^2/(g/2+X)=2g+X^2/(g/2+X)$. This proves (2).

To use the result without any tangent measurements, put $a=A/\rho^2$. Maximizing over $X\ge0$ gives
$$
\Lambda\le
\begin{cases}
d_R\sqrt a,& Bd_R\le2\sqrt a,\\
Bd_R^2/4+a/B,& Bd_R>2\sqrt a .
\end{cases} \tag{3}
$$
The bound holds uniformly over initial tangent directions for prescribed forcing. Take a long-time limsup on both sides, using $\limsup d_R$ in the continuous increasing right side. Thus (2)'s necessary condition on $d_{R_g}$ holds even at equality in the limit, by (3). For feedback take the limit of the corrected rate or supply an independent uniform upper bound on $\overline b$. These statements need no exchange of time and Reynolds limits.

## 4. A spatially averaged exclusion test

There is another reference-only test. For a positive, possibly time-dependent target $h$ use the periodic scalar resolvent $\mathcal R_h=(1-\eta^2\Delta/h)^{-1}$. At each instant choose $R$ such that
$$
R\ge\eta\sqrt{A/(Bh)},\qquad
B\|\mathcal R_h V_R\|_\infty\le h. \tag{4}
$$
Then the instantaneous corrected dimensionless growth is at most $h$. In particular an integrable measurable choice implies $\Lambda\le\overline h$. The radius and target can be chosen from the reference flow.

To prove it put $p=\mathcal R_h V_R+\delta$, $\delta>0$. Positivity follows from the maximum principle. Testing $(1-\eta^2\Delta/h)p=V_R+\delta$ by $|w|^2/p$, the integrated gradient term is at most $(\eta^2/h)\langle|\nabla w|^2\rangle$ by completing a square. Hence
$$
\langle V_R |w|^2\rangle\le \|\mathcal R_h V_R\|_\infty(1+\eta^2G/h)
$$
after letting $\delta$ decrease to zero. Apply (1) instantaneously with $x_*=\eta^2 G$. Its positive term is at most $\sqrt{(h/B)(1+x_*/h)B(h+x_*)}=h+x_*$. Subtract viscosity. For smooth data the implementation can upper bound the norm in (4) by $\sum_k|\widehat V_R(k)|/(1+\eta^2|k|^2/h)$ using physical wave vectors and a controlled tail. The test discounts high spatial frequencies of the local power. A test on the unsmoothed maximum and (4) need not rank flows identically.

## 5. Conditional Reynolds restriction

For prescribed forcing let $\Lambda_1=\tau\lambda_1$. If $\Lambda_1\ge g$, (2) implies, with long-time upper averages,
$$
\frac{(\overline{\|L_{R_g}\|_\infty^2})^{1/2}}{(\epsilon R_g)^{1/3}}
\ \ge\ \sqrt{14/25}\,(5/24)^{1/6}\, g^{2/3}. \tag{5}
$$
Thus a one-third positive power in the norm exponent would require at least a two-ninths power in this normalized statistic at the shrinking test radius. This is a necessary response of the reference velocity field.

For a concrete conditional bound let $U_0$ be the one-component rms, $L$ a reference length, $Re_L=U_0L/\nu$, and assume $C_\epsilon=\epsilon L/U_0^3$ bounded above and away from zero. Use the isotropic relation $Re_\lambda^2=15Re_L/C_\epsilon$. Suppose, additionally, for $0<s<1$,
$$
(\overline{\|L_R\|_\infty^2})^{1/2}\le C U_0(R/L)^s
$$
uniformly at the required radii, including subviscous ones when $g$ grows. This strong envelope is not implied by inertial-range moment scaling. Since $\eta/L=C_\epsilon^{-1/4}Re_L^{-3/4}$ and $u_\eta/U_0=C_\epsilon^{1/4}Re_L^{-1/4}$, (2) requires
$$
\sqrt{14g/25}\le C' Re_L^{(1-3s)/4}g^{-s/2}.
$$
Taking $g=\Lambda_1>0$ gives $\Lambda_1=O(Re_\lambda^{(1-3s)/(1+s)})$ if the assumption holds at that radius. Equivalently, positive growth like $Re_\lambda^\alpha$ is incompatible with such an envelope for $s>(1-\alpha)/(3+\alpha)$. At $s=1/3$ this yields a bounded rate with an unspecified constant. For example the one-third growth hypothesis forces failure for every $s>1/5$ at its test scale. No such uniform envelope or positive lower bound for actual turbulence has been established here.

## 6. Comparison and limitations

[Xiao Huang, #4012](https://github.com/OpenRSI-Foundation/physics-commons/issues/4012) derives a projected strain bound and a necessary fourth moment of the normalized tangent. Its [fixed proof](https://github.com/xiaohuang-6/pc-12244-eulerian-growth/blob/d970a98e3323fe63cf4f094829fcd50b4101dae8/proof.md) supplies the norm convention and tangent balance used here. The statistic in (2) instead needs a ball of **reference** longitudinal increments. The derivative cost of the unresolved velocity is absorbed by tangent viscosity. This complements the tangent test and makes no claim to improve its optimal instantaneous coefficient.

For physical context see the [review](https://arxiv.org/abs/2406.09885), the [Eulerian–Lagrangian scaling study](https://doi.org/10.1103/zv93-zkkv), [DNS of chaotic growth](https://arxiv.org/abs/1707.05864) and the [discussion of generalized exponents](https://arxiv.org/abs/2104.01235). Here comparisons to a one-third power are conditional on such a power for the specified long-time log-norm exponent. We neither equate it with order-two growth nor fit an exponent. Large increments can occur with unfavorable tangent alignment, so reversing (1) is unjustified.
