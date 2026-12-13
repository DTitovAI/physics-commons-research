# The full initial layer in the limit of small inertia

This proves Theorem 2 in [the main proof](proof.md). Equations (5)–(9) refer to that proof. Time derivatives below are in particle labels. All Wiener norms are taken in those labels. A subscript $M$ on constants permits dependence on $M,q,r$.

## 1. The fast, unforced map

Use the unforced Navier–Stokes evolution from $w$ at unit viscosity. Denote its material velocity by $V(\sigma)$, $H_f=\nabla_a V$, $D_f=F_f-I$. At this scale its equations are (6) with inertia one, $q=0$ and no stress term. Thus
$$
 V_\sigma-\Delta V=\operatorname{div}
 [V_{D_f}(H_f)+J_{D_f}(V\otimes V)] .
$$
Here $V_D$ is the viscous correction operator, distinct from the velocity $V$. For some $\kappa>0$ the estimate
$$
 \sup_{\sigma\ge0} e^{\kappa\sigma}\|V(\sigma)\|_{-1}
 +\int_0^\infty e^{\kappa\sigma}
   (\|H_f\|+\|V\|^2)\,d\sigma
 \le C\|w\|_{-1}                                                  \tag{10}
$$
holds under the smallness assumption. Indeed for $\kappa$ below half the first nonzero eigenvalue the weighted heat equation bounds the first two terms involving $V,H_f$ by a constant times the initial norm and integrated weighted flux. On each Fourier mode this follows from the kernel $|k|^2 e^{-(|k|^2-\kappa)\sigma}$ of integral at most two. The nonlinear flux is controlled by $\|D_f\|\|H_f\|+\|V\|_{-1}\|H_f\|$ up to constants. As $\sup\|D_f\|\le\int\|H_f\|$, the same small bootstrap as in (8) closes. The squared velocity follows by interpolation. This proves (10) first on smooth intervals. It implies integrability of the physical Lipschitz norm. The velocity energy estimates of the appendix with zero stress then give global smoothness. In every fixed Sobolev order the physical velocity decays exponentially by Poincaré and Gronwall. Its spatial derivatives of every order are time integrable in supremum norm by higher estimates. Differentiating the particle ODE successively now gives smooth convergence to a volume-preserving $Y_\infty$ with invertible gradient, also close to the identity in $C^1$.

Write $D_\infty=F_\infty-I$, $\Sigma_f=F_fF_f^T-I$, $\Sigma_\infty=F_\infty F_\infty^T-I$. In particular
$$
 \|D_f(\sigma)-D_\infty\|+\|\Sigma_f(\sigma)-\Sigma_\infty\|
 \le C\|w\|_{-1}e^{-\kappa\sigma}.
$$
The small constants in (10) do not depend on higher derivatives.

## 2. The slow solution and its time derivative

Start (A1) at zero inertia from the positive definite tensor (3), in labels with $X(0)=Y_\infty$. In (5) the initial variables in these labels are $D_\infty,\Sigma_\infty$ and exactly the original $E_0$. The zero-inertia form of (8) applies because both initial norms are $O(\|w\|_{-1})$. This proves existence and smallness of $\sup\|D_s\|+\int\|H_s\|+\sup\|\Sigma_s\|+\int\|\Sigma_s\|$, where $H_s=\nabla_a U_s$.

We will use
$$
 \sup_{t\ge0}(\|H_s\|+\|U_s\|+\|\partial_t\Sigma_s\|)
   +\int_0^\infty(\|\partial_t U_s\|_{-1}+\|U_s\|^2)\,dt
 \le C_M .                                                       \tag{11}
$$
To see this, solve (6) at zero inertia by applying $\nabla(-\Delta)^{-1}\operatorname{div}$ on the mean-zero space. Its order-zero multiplier is bounded. Absorb the small $V_{D_s}(H_s)$ contribution. This bounds $\|H_s\|$ pointwise by $C_q(\|\Sigma_s\|+M e^{-rt})$ and bounds the velocity by Poincaré in the Wiener norm. Equation (5) gives both a supremum and a time integral bound on $\partial_t\Sigma_s$. Differentiate the same elliptic solve in time. The term with $V_{D_s}(\partial_t H_s)$ is again absorbed. All remaining terms are bounded by a constant times
$$
 \|\partial_t\Sigma_s\|+M e^{-rt}
 +\|H_s\|(\|H_s\|+\|\Sigma_s\|+M e^{-rt}),
$$
which is integrable. Inverse derivatives on the mean-zero torus now give (11).

## 3. Combined approximation and its residual

Use $F_a,U_a,\Sigma_a$ of the theorem and $D_a=F_a-I$. Thus
$$
 D_a=D_f(t/m)+D_s(t)-D_s(0),\quad
 H_a=m^{-1}H_f(t/m)+H_s,\quad D_a(0)=\Sigma_a(0)=0 .
$$
The approximation has the required small norms for (9) when $m$ is sufficiently small. Indeed the fast velocity has the invariant scaling in $\mathcal X$, the differences $D_f-D_\infty,\Sigma_f-\Sigma_\infty$ have the preceding exponential estimates and (11) controls the extra $m$-weighted supremum. The relation $\partial_t D_a=H_a$ is exact. This sum of displacements need not define a volume-preserving map. We evaluate the extended analytic operators of (6) on it. Only the two physical evolutions and their limits use volume preservation.

Below omit the arguments $\sigma=t/m$ on fast fields. The two coefficient comparisons are
$$
 \begin{split}
 \|D_a-D_f\|+\|\Sigma_a-\Sigma_f\|&\le C_M t,\\
 \|D_a-D_s\|+\|\Sigma_a-\Sigma_s\|&\le C e^{-\kappa t/m}.
 \end{split}                                                      \tag{12}
$$
The first follows from (11), the second from (10). Define $Q_*$ as the residual of the $\Sigma$ equation when evaluated on the approximation. The fast $\Sigma_f$ solves that equation in fast time with $r=0$. The stretching term
$$
 H B(I+\Sigma)+(I+\Sigma)B^TH^T
$$
is linear in $H$ with locally Lipschitz coefficients in $D,\Sigma$. Splitting $H_a$ and using (12) bounds $\|Q_*\|$ by
$$
 C_M\left[(t/m)\|H_f\|+e^{-\kappa t/m}(1+\|H_s\|)\right].
$$
The term without $H_s$ includes the excess relaxation of $\Sigma_f-\Sigma_\infty$. The time integral is $O_M(m)$ by (10)–(11).

For the momentum residual, add the fast equation divided by $m$ to the zero-inertia equation and compare with (6) for the approximation. All errors enter as divergences. The extra $m\partial_t U_s$ can be written as the divergence of a flux of norm at most $m\|\partial_t U_s\|_{-1}$ using an inverse derivative. The viscous correction mismatch is at most
$$
 C_M\big[(t/m)\|H_f\|+e^{-\kappa t/m}\|H_s\|\big].
$$
The combined $q$ terms, including the inherited tensor, differ from the slow stress flux by at most $C_M e^{-\kappa t/m}$. The remaining pressure mismatch comes from
$$
 m J_{D_a}(U_a\otimes U_a)-m^{-1}J_{D_f}(V\otimes V).
$$
Its norm is bounded by
$$
 C_M\big[(t/m)\|V\|^2+\|V\|\,\|U_s\|+m\|U_s\|^2\big].
$$
These are integrable with total $O_M(m)$ by the exponential first moments from (10), $\int\|V\|\,d\sigma\le C\int\|H_f\|\,d\sigma$ and (11). Thus the residual flux $P_*$ satisfies
$$
 \int_0^\infty (\|P_*\|+\|Q_*\|)\,dt\le C_M m .
$$
The weighted initial velocity mismatch is $m\|U_s(0)\|_{-1}\le C_M m$. Apply (9) to the exact solution and the approximation. This proves (4), including the supremum bound for the deformation by integration. Equation (5) gives the conformation estimate. At every $t_0>0$ the integrated velocity-gradient error relative to the slow flow on $[t_0,\infty)$ is at most $C_M m+C e^{-\kappa t_0/m}$. The theorem compares material fields. It does not assume a uniform composition estimate for high-frequency Eulerian data.

## 4. A nonzero retained shear and a sharp rate

On the unit torus choose $C_0=I$ and $w=(W(y),0)$ where $W$ is a small single sine mode of wave number $k>0$. Set $l=W'/k^2$. The fast solution is a decaying shear with terminal deformation gradient $I+l e_1\otimes e_2$. Formula (3) therefore gives
$$
 C_{\rm eff}=\begin{pmatrix}1+l^2&l\\l&1\end{pmatrix}.
$$
In the slow shear $C_{22}=1$, the Stokes solve gives $\partial_y u_1=-q C_{12}$ and $C_{12}=l e^{-(r+q)t}$. Starting directly from the identity instead would give zero off-diagonal stress at all times.

This can be checked in the full equation without using the convergence proof. Write $a=k^2/m$. With actual velocity gradient $z=\partial_y u_1$ and $v=C_{12}$, the equations reduce to
$$
 z'=-az-aqv,\qquad v'=z-rv,\qquad z(0)=a l,\quad v(0)=0 .
$$
The transverse normal component stays one and the other normal component solves a forced scalar damped equation. With $\lambda_f>\lambda_s$ the two decay rates for sufficiently large $a$,
$$
 v(t)=l\,\frac{a}{\lambda_f-\lambda_s}
             (e^{-\lambda_s t}-e^{-\lambda_f t}),\qquad
 \lambda_f+\lambda_s=a+r,\quad\lambda_f\lambda_s=a(r+q).
$$
The approximation has $v_a=l(e^{-(r+q)t}-e^{-at})$. Expanding the smaller root gives $\lambda_s=r+q+q(r+q)/a+O(a^{-2})$ and $a/(\lambda_f-\lambda_s)=1+(r+2q)/a+O(a^{-2})$. At the fixed time $t=1/(r+q)$ we obtain
$$
 \lim_{m\downarrow0}\frac{v(t)-v_a(t)}{m}=
              \frac{l(r+q)}{e k^2}\ne0
$$
as a spatial function. Hence order $m$ in (4) cannot generally be improved for this approximation. The finite stress change comes from velocity data of size $1/m$ in this example. For a fixed initial velocity the scaled datum tends to zero, so this particular memory of the fast motion vanishes.
