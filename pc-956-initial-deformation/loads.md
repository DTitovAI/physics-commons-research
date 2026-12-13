# Joint large-load and small-inertia estimate

This strengthens the [basic result](proof.md) on a different class. The part of initial stress that drives motion may itself be arbitrarily large. The argument transfers the stable Stokes stiffness estimate from the companion PC-723 calculation. The required facts, with proofs, are in [stiffness.md](stiffness.md). Use the variables of [coordinates.md](coordinates.md) and the fast and slow comparison in [layer.md](layer.md).

## 1. Statement

**Theorem 3.** Fix $q,r>0$ and a profile $A$ with $\operatorname{div}A=\nabla p_0$ as in the [stiffness appendix](stiffness.md), including the positive gap (1) uniform for the chosen integer dilations $A_N=A(Na)$. This includes every dilation of a sum of a nonnegative divergence-free symmetric matrix and a nonnegative scalar times the identity with strictly positive sum of the two uniform lower bounds. Take smooth periodic data
$$
 C_0=I+K(A_N+R),\quad K\ge0,\quad R^T=R,\qquad
 u_0=w/m,\quad \operatorname{div} w=0,\quad \int w=0 .
$$
Write
$$
 \rho=\|R\|,\quad g=\|\Pi R\|,\quad
 d_*=\|w\|_{-1}+g,\qquad \mu=m(1+K).
$$
There are positive constants $\epsilon,C$ independent of $K,N$ and of the frequencies of $w,R$ such that for
$$
 \rho+\|w\|_{-1}\le\epsilon,\qquad 0<\mu\le\epsilon                 \tag{13}
$$
the physical solution is globally smooth, unique and has positive definite conformation, with
$$
 m\sup\|U\|_{-1}+\int_0^\infty\|H\|\,dt\le C d_* .
$$
Here $U=u\circ X$ and $H=\nabla_a U$. The two auxiliary evolutions in Theorem 2 are also global. With the same approximation as there, let $C_a=I+\Sigma_a+K e^{-rt}F_a(A_N+R)F_a^T$ in labels. We have
$$
 \begin{split}
 &\sup_{t\ge0}\left(\|F-F_a\|+\|\Sigma-\Sigma_a\|
    +m\|U-U_a\|_{-1}+\frac{\|C\circ X-C_a\|}{1+K}\right)\\
 &\qquad +\int_0^\infty\|\nabla_a(U-U_a)\|\,dt\le C\mu d_* .        \tag{14}
 \end{split}
$$
The $mK$ scale in the large-load error is sharp for this approximation, already for a shear. The restrictions (13) are sufficient for this proof. No necessity for regularity is asserted.

For example the nonconstant matrix
$$
 A=\operatorname{diag}(2+\cos(2\pi a_2),2+\sin(2\pi a_1))+
          (2+\cos(2\pi(a_1+a_2)))I
$$
has gap at least two. An off-diagonal perturbation $R_{12}=R_{21}=\eta(\cos(2\pi j a_1)+\sin(2\pi l a_2))$ with other entries zero gives $\|\Pi(C_0-I)\|=2K|\eta|$ for any positive integers $j,l$. Thus (13) need not meet (1) of the basic result even remotely.

There is a fixed-inertia corollary. If $u,C,p$ solve (A1) with inertia $m/L^2$ for a positive integer $L$, the fields $L^{-1}u(t,Lx),C(t,Lx),p(t,Lx)$ solve it with inertia $m$. Both sides of the momentum equation scale by $L$ relative to the smaller-inertia equation, and the conformation equation is unchanged. Thus any fixed $m>0$ and load $K$ are allowed for data repeated on sufficiently fine cells, satisfying the other hypotheses on a single cell. In these examples the initial velocity is $(L/m)w(Lx)$ and its energy can grow without bound for fixed $w\ne0$.

## 2. A forced material Stokes estimate

Let $k=K e^{-rt}$. For any small gradient $D$ and small matrix $\Sigma$ put $F=I+D$, and define
$$
 \begin{split}
 J(D,\Sigma,t)&=-q\mathcal P_D S,\qquad
 S=\Sigma (I+\operatorname{cof}D)+k[\mathcal T_N(D)+FR].
 \end{split}                                                      \tag{15}
$$
The solve $\mathcal P_D$ uses the cofactor extension in the stiffness appendix. For physical maps this is exactly the material gradient of the instantaneous Stokes velocity for the given stress, with no inertia. Indeed the inherited flux is $k F(A_N+R)$, and one subtracts $k p_N F^{-T}$ as pressure and the divergence-free flux $k(A_N-p_N I)$. The factor $q$ multiplies all stress contributions. The extension in (15) is only an algebraic definition off the volume constraint.

Consider paths, which need not preserve volume, satisfying
$$
 D_t=H=J+\Phi,\qquad
 \Sigma_t=-r\Sigma+H B(I+\Sigma)+(I+\Sigma)B^T H^T+Q,
 \qquad B=(I+D)^{-1}.                                            \tag{16}
$$
Here $D,H,\Phi$ are mean-zero row gradients and $\partial_t$ is at fixed label. In (16) we always use the inverse, even though (15) always uses the cofactor. For a physical solution $\Phi$ is the actual gradient minus its instantaneous Stokes value and $Q=0$.

For any time interval $[0,T]$ write $|f|_1=\int_0^T\|f\|\,dt$, $|f|_\infty=\sup_{[0,T]}\|f\|$. While $\rho+|D|_\infty+|\Sigma|_\infty$ is sufficiently small, one has
$$
 |J|_1+|H|_1+|D|_\infty+|\Sigma|_\infty+|\Sigma|_1
 \le C(\|D(0)\|+\|\Sigma(0)\|+g+|\Phi|_1+|Q|_1).                 \tag{17}
$$
Also, for two such paths with the same $K,A_N,R$ and small $|H_i|_1+|J_i|_1+|\Phi_i|_1+|Q_i|_1$, the left side on their differences is bounded by
$$
 C(\|\Delta D(0)\|+\|\Delta\Sigma(0)\|+|\Delta\Phi|_1+|\Delta Q|_1).  \tag{18}
$$
The constants do not depend on $K$ or $T$.

To prove these, put $z=\Pi J$ and $\mathcal A_N=\Pi\mathcal T_N$ on the projected space. The trace condition of the solve gives $\|J\|\le2\|z\|$ and, by subtraction,
$$
 \|\Delta J\|\le 2\|\Delta z\|+C\|J_2\|\|\Delta D\|.
$$
Indeed the unprojected longitudinal component is determined by the trace, and $\operatorname{tr}J=-\operatorname{tr}(J(\operatorname{cof}D)^T)$. Differentiate (15) along (16). The projected equation has the form
$$
 z'+(r+q)z+q k\mathcal A_N z
  =(1+k)\big(\mathcal E[J]+\mathcal M[\Phi]\big)+\mathcal L[Q].  \tag{19}
$$
These coefficient operators are uniformly bounded and uniformly Lipschitz in $D,\Sigma$, with $\|\mathcal E\|\le C(\|D\|+\|\Sigma\|+\rho)$.

Here are details of the coefficient bookkeeping. The $-r\Sigma$ and $k'=-rk$ terms give $-rz$. The $Q$ term gives $-q\Pi\mathcal P_D[Q(I+\operatorname{cof}D)]$. The remaining terms are linear in $H$, affine in $k$ and analytic in $D,\Sigma,R$ with bounded first and second derivatives after division by $1+k$, by (5) of the stiffness appendix. At $D=\Sigma=R=0$ they are
$$
 -q\Pi(H+H^T)-q k\Pi\mathcal T_N(H)
  =-q\Pi H-q k\Pi\mathcal T_N(H),
$$
since $\Pi H^T=0$ for row gradients. Use the full coefficient on $\Phi$. In the term on $J$, replacing $J$ by $z$ in $\mathcal T_N(J)$ leaves a coefficient of size $O(\|D\|)$ after division by $1+k$, by the explicit trace formula above. This proves the bounds in (19) including Lipschitz dependence.

By (6) of the stiffness appendix, the propagator from $s$ to $t$ on the left of (19) has norm bounded by
$$
 C\exp\{- (r+q)(t-s)-c k(s)(1-e^{-r(t-s)})\}.
$$
Its integral over $t\ge s$ is at most $C/(1+k(s))$. Split at $t-s=1$ and use $1-e^{-rv}\ge (1-e^{-r})v$ for $0\le v\le1$. This cancels the entire large factor in (19) after integrating Duhamel. The initial $\|z(0)\|/(1+K)$ is bounded by $C(\|D(0)\|+\|\Sigma(0)\|+g)$ by (15), since at zero deformation and zero $\Sigma$ the response is $-qK\Pi R$. Absorb the small $\mathcal E$ term. Integration of (16), including the scalar damping on $\Sigma$, proves (17).

On subtraction, the same calculation bounds $|\Delta z|_1$ by (18) plus
$$
 C\delta(|\Delta J|_1+|\Delta D|_\infty+|\Delta\Sigma|_\infty),
$$
where $\delta$ is the common smallness bound on the two paths and $\rho$. Indeed differences of coefficients are multiplied by the integrable small $J_2,\Phi_2,Q_2$ after the same kernel cancellation. The initial difference divided by $1+K$ uses uniform Lipschitz continuity of $J/(1+K)$. Use the trace difference bound and subtract (16). The error from differences of stretching coefficients costs at most $C|H_2|_1(|\Delta D|_\infty+|\Delta\Sigma|_\infty)$. Absorbing proves (18).

## 3. The inertial lag

For the physical flow take $U_*$ to be the mean-zero primitive of $J$ and $W=U-U_*$, so $\Phi=\nabla_a W$. In (16) use zero initial $D,\Sigma$ and $Q=0$. By direct differentiation of (15),
$$
 \|J_t\|\le r\|J\|+C(1+k)\|H\|,
 \qquad
 |J|_\infty+|J_t|_1\le C(1+K)(g+|\Phi|_1) .                      \tag{20}
$$
The last step uses (17) and the initial response. The pressure operator $J_D$ below is the one in [Section 2 of the basic proof](proof.md), distinct from the gradient $J$ in (15). Subtract the instantaneous Stokes equation at the same $D,\Sigma$ from the full material momentum equation. This gives
$$
 m W_t-\Delta W=\operatorname{div}
   [V_D(\Phi)+m J_D(U\otimes U)]-m\partial_t U_* .               \tag{21}
$$
The pressure from the conformation cancels exactly, since the physical and instantaneous velocities are both divergence-free in space. The last term is a divergence with flux norm at most $C m\|J_t\|$ by two inverse derivatives. For a mean-zero velocity define
$$
 X_m(v)=m\sup_{[0,T]}\|v\|_{-1}+|\nabla_a v|_1 .
$$
The scalar heat estimate (or the heat part of (7) in the basic proof) bounds this quantity by a constant times the initial weighted norm plus integrated flux. In particular $m\int\|v\|^2\le X_m(v)^2$. On intervals of smallness for (17), (20)–(21) yield
$$
 \begin{split}
 X_m(U)&\le C(g+X_m(W))\quad (\mu\le1),\\
 X_m(W)&\le C\big[\|w\|_{-1}+\mu(g+X_m(W))+
                      |D|_\infty X_m(W)+X_m(U)^2\big].
 \end{split}                                                     \tag{22}
$$
In the first line use (17) for the gradient integral and (20) for the weighted supremum. For the second, $m\|U_*(0)\|_{-1}\le CmKg$.

Start with $|D|_\infty,|\Sigma|_\infty,X_m(W)$ below a small fixed cutoff. This holds initially by (13). First choose the cutoff and $\mu$ small enough to absorb the linear and quadratic terms in $X_m(W)$, then reduce the data threshold. Equations (17), (20) and (22) put all three quantities below half the cutoff and bound them by $C d_*$. This gives the global assertion by (A3)–(A4), because (5) of the basic proof gives bounded conformation for each finite $K$. No constant in (22) depends on $K$.

## 4. Comparing the lag to the fast pulse

Use the fast map from [Section 1 of the layer proof](layer.md), $P(t)=m^{-1}V(t/m)$, $D_f=F_f-I$, $H_f=\nabla_a V$, $h_f(t)=\nabla_a P(t)$. Fast fields other than $V,H_f$ are evaluated at $t/m$ below. Estimate (10) there gives $X_m(P)\le C d_*$ as well as
$$
 \int_0^\infty t(\|h_f\|+m\|P\|^2)\,dt\le C m d_*,\qquad
 \int_0^\infty\|P\|\,dt\le C d_* .                               \tag{23}
$$
We claim
$$
 E=X_m(W-P)\le C\mu d_* .                                        \tag{24}
$$
Subtract the rescaled fast equation for $P$ from (21). The initial mismatch is $-U_*(0)$ and the acceleration forcing is as in (21), costing $C\mu d_*$ together. In the viscous and pressure terms the change from $D_f$ to $D$ on the pulse costs at most
$$
 C\int_0^T \|D-D_f\|(\|h_f\|+m\|P\|^2)\,dt\le C d_* E+C\mu d_*^2,
$$
since $D(0)=D_f(0)=0$ and
$\|D-D_f\|\le E+t|J|_\infty\le E+C t(1+K)d_*$ by (20). The viscous term on $\Phi-h_f$ costs at most $C d_* E$. In the remaining velocity product, replacing $P$ by $W$ costs at most $C d_* E$ by interpolation and Cauchy–Schwarz. To replace $W$ by $U=W+U_*$, use
$$
 m\int_0^T(\|U_*\|^2+2\|U_*\|\|W\|)\,dt
 \le C m |J|_\infty (|J|_1+|\Phi|_1)\le C\mu d_*^2.
$$
This uses Poincaré and (17), (20). The heat bound on the difference and absorption prove (24).

## 5. Uniform accuracy throughout both time scales

The slow initial data in (3) of the basic proof have $\|D_\infty\|+\|\Sigma_\infty\|\le C\|w\|_{-1}$ in their initial labels. The slow evolution solves (16) with $\Phi=Q=0$. Estimate (17), continuity and (A4) give global smoothness and bound the norms in (17) by $C d_*$. The analog of (20) gives $|H_s|_\infty\le C(1+K)d_*$. In particular
$$
 \|D_s(t)-D_\infty\|+\|\Sigma_s(t)-\Sigma_\infty\|
 \le C t(1+K)d_* .
$$
Write $D_a=D_f+D_s-D_\infty$, $\Sigma_a=\Sigma_f+\Sigma_s-\Sigma_\infty$, $H_a=h_f+H_s$ as in Theorem 2. From (10) of the layer proof,
$$
 \|D_a-D_s\|+\|\Sigma_a-\Sigma_s\|\le C d_*e^{-\kappa t/m}.
$$
Regard the approximation as a path in (16). Its driving term is
$\Phi_a=h_f+J(D_s,\Sigma_s,t)-J(D_a,\Sigma_a,t)$.
The uniform Lipschitz bound on $J/(1+K)$ therefore gives $|\Phi_a-h_f|_1\le C\mu d_*$. In the $\Sigma$ equation split $H_a$ into its two pieces. The fast piece has no relaxation and uses the coefficients at $D_f,\Sigma_f$, the slow piece uses those at $D_s,\Sigma_s$. Thus its residual obeys
$$
 \|Q_a\|\le C t(1+K)d_*\|h_f\|
 + C d_* e^{-\kappa t/m}(\|H_s\|+r),
 \qquad |Q_a|_1\le C\mu d_* .
$$
Here we used (23) and the slow supremum estimate. These bounds and $\int\|H_a\|\le C d_*$ verify all the smallness conditions in (18) for this path, including the integral of its $J=H_a-\Phi_a$.

Since $|\Phi-\Phi_a|_1\le C\mu d_*$ by (24), (18) proves the integrated gradient and supremum deformation and $\Sigma$ estimates in (14). For the weighted velocity use (24) and $m(|J|_\infty+|H_s|_\infty)\le C\mu d_*$. For the conformation use the boundedness of $\|A_N+R\|$ and its reconstruction from $F,\Sigma$. This finishes the uniform comparison.

## 6. The load factor cannot in general be dropped

Let $C_0=(1+K)I$, $w=(W_0(y),0)$ with $W_0$ a small nonzero sine mode, and $\lambda$ its positive Laplace eigenvalue. Write $l=W_0'/\lambda$. For $s=t/m$ define $Z=m\,\partial_y u_1$ and $v=C_{12}/K$. The exact shear equations are
$$
 Z'=-\lambda Z-\lambda q mK v,\qquad
 v'=(K^{-1}+e^{-rms}) Z-rm v,\qquad Z(0)=\lambda l,\quad v(0)=0.
$$
Indeed $C_{22}=1+K e^{-rt}$ is spatially constant and the shear components stay in one mode. Along any limit $K\to\infty$, $mK\to0$, continuous dependence of this linear system gives, uniformly on compact fast intervals, $Z\to Z_f=\lambda l e^{-\lambda s}$ and $v\to l(1-e^{-\lambda s})$. Integrating the first equation gives
$$
 (Z-Z_f)/(mK)\longrightarrow
 -q l(1-e^{-\lambda s}-\lambda s e^{-\lambda s}).
$$
For the approximation $Z_a=Z_f-m q C_{s,12}(ms)$, where $C_{s,12}$ is the slow shear component. It starts at $(1+K)l$ and decays at rate $r+q(1+K e^{-rt})$. Thus $C_{s,12}(ms)/K\to l$ uniformly on compact fast intervals, and
$$
 (Z-Z_a)/(mK)\longrightarrow q l(1+\lambda s)e^{-\lambda s}.
$$
The integral of the norm of this limit on $[0,1/\lambda]$ is positive. Since $dt=m\,ds$, this is also the limit of the integrated velocity-gradient error divided by $mK$ on the corresponding physical interval. The linear dependence on $m(1+K)$ in (14) is sharp in this sense.
