# Nonlinear velocity. A uniform fifth-order flux fusion estimate

## 1. Observable, hypotheses and conclusion

Use smooth statistically stationary, homogeneous incompressible Navier–Stokes solutions on a periodic box with viscosity $\nu>0$ and ordinary forcing $f$. A space and stationary ensemble average is denoted by brackets. Expectations, integrals and stationary integrations by parts below are assumed well defined. We use physical time. No stochastic differential forcing term is present. All uniform statements concern families of such solutions, without an existence claim for a turbulent limit.

Write $\bar a_l=G_l*a$ for a smooth, nonnegative, even probability filter supported in a ball of radius $l$ and rescaled from one kernel. Put $\tau_l(a,b)=\overline{ab}_l-\bar a_l\bar b_l$ componentwise and
$$
 \Pi_l=-\partial_j\bar u_{l,i}\,\tau_l(u_i,u_j),\qquad
 W_R=|\psi_R*u|^2,\qquad D=\nu|\nabla u|^2.
$$
Repeated indices are summed. The real smooth unit-scale kernel $\psi$ has integral zero and support inside the unit ball, $\psi_R(y)=R^{-d}\psi(y/R)$. Let $A_R$ be the local RMS velocity increment over a fixed probability window as in [the scalar calculation](proof.md), $U^5=U_R^5=\langle A_R^5\rangle>0$. Assume $A_R>0$ almost surely. Take $r=\lambda R$ with $0<\lambda\le1$, $\epsilon=\nu/(RU)\le1$.

Assume for some $0<h\le1$ and all $|y|\le 6R$ the following uniform bounds in physical space and ensemble probability, with $\delta_y a=a(x+y)-a(x)$,
$$
 \|\delta_y u\|_5\le C U (|y|/R)^h,\qquad
 \|\delta_y p\|_{5/2}\le C U^2,\qquad
 \|\delta_y f\|_{5/2}\le C U^2/R .
$$
Pressure has units of velocity squared. Its bound is an input, not inferred from a local velocity bound. Define
$$
 C_R(\lambda)=\frac{R\langle W_R\Pi_r\rangle}{U^5},\qquad
 b_R=\frac{R\langle W_R D\rangle}{U^5}.
$$
Then with constants independent of the two scales and viscosity,
$$
 0\le b_R\le C,\qquad
 |C_R(\lambda)-b_R|\le C\left(\lambda^h+\epsilon\lambda^{2h-2}\right).       \tag{1}
$$
Importantly there is no hypothesis on the joint moment of the dissipation with a supremum of velocity derivatives. The proof below controls just the smoothed tests that arise.

## 2. The identity with a moving test

Let
$$
 k_l=\tfrac12\tau_l(u_i,u_i),\quad
 J_{l,j}=\tfrac12\int G_l(y)|u(x-y)-\bar u_l(x)|^2
       (u_j(x-y)-\bar u_{l,j}(x))\,dy+\tau_l(p,u_j).
$$
Subtract the resolved kinetic energy equation (filtered momentum dotted with $\bar u_l$) from the filtered kinetic energy equation. The convective flux difference after removing $\bar u_{l,i}\tau_l(u_i,u_j)$ is $\bar u_l k_l$ plus the third central moment above. This gives
$$
 \partial_t k_l+\nabla\cdot(\bar u_l k_l+J_l)
 =\Pi_l-\bar D_l+\tau_l(u_i,f_i)+\nu\Delta k_l+\nu|\nabla\bar u_l|^2 .
$$
Write $L_l=\partial_t+\bar u_l\cdot\nabla$. For any suitable stationary smooth test $V$ transported or generated along with the solution, integration by parts gives
$$
 \langle V(\Pi_l-\bar D_l)\rangle =
 -\langle k_l L_l V + J_l\cdot\nabla V+ V\tau_l(u_i,f_i)
       +\nu k_l\Delta V+\nu V|\nabla\bar u_l|^2\rangle.              \tag{2}
$$
Dropping the time derivative of a random test alone is generally incorrect.

For $t=l/R\le1$, expansions in increments and Hölder give
$$
 \|k_l\|_{5/2}\le C U^2t^{2h},\quad
 \|J_l\|_{5/3}\le C U^3(t^{3h}+t^h),\quad
 \|\tau_l(u_i,f_i)\|_{5/3}\le C U^3 t^h/R,\quad
 \|\nabla\bar u_l\|_5\le C Ut^{h-1}/R.
$$
Take $V=|v|^2$ for $v=K_R*u$ with any fixed smooth mean-zero kernel supported in the ball of radius $4R$ after scaling. Translates and fixed dimensionless derivatives are allowed, with constants uniform for bounded kernel families. We have
$$
 \|\nabla^j V\|_{5/2}\le C U^2/R^j\quad(j=0,1,2),\qquad
 \|L_l V\|_{5/3}\le C U^3/R .
$$
For the last bound compute $L_l v_i$ from the momentum equation. Its convective term is
$$
 -\int (\partial_jK_R)(y)[u_i(x-y)-u_i(x)]
                       [u_j(x-y)-\bar u_{l,j}(x)]\,dy .
$$
The subtracted constant in the first factor integrates to zero by incompressibility. The second difference is bounded in $L^5$ by $C U$ by averaging increments. The pressure term uses $\nabla K_R$ on pressure differences, the viscous one uses $\nu\Delta K_R$ on velocity differences, and the force term uses $K_R$ on force differences. Each is $O(U^2/R)$ in $L^{5/2}$, using $\epsilon\le1$. Multiplying by $2v$ gives the claimed bound.

Thus (2) with $V=W_R$ bounds $R|\langle W_R(\Pi_r-\bar D_r)\rangle|/U^5$ by the right side of (1). At $l=R$ the same estimates, including $\|\Pi_R\|_{5/3}\le C U^3/R$, give
$$
 \langle V\bar D_R\rangle\le C U^5/R                                         \tag{3}
$$
for all the above squared filters, also under bounded positive mixtures of them.

## 3. Moving the dissipation filter without a new mixed-moment assumption

For an integer $m>1+d/2$ put $v=\psi_R*u$ and
$$
 Z(x)=\sum_{|\eta|\le m}\int_{|z|<3}
        |R^{|\eta|}\partial^\eta v(x+Rz)|^2\,dz .
$$
This is a finite-mass mixture allowed in (3). For each shift $|y|\le R$, the integral defining $Z(x-y)$ covers the rescaled ball $|z|<2$ about $x$. Sobolev embedding on this fixed ball and the product rule imply
$$
 W_R(x)+R\sup_{|a|\le R}|\nabla W_R(x+a)|\le C\bar Z_R(x).
$$
Now positivity of $D$ and evenness of $G$ yield
$$
 \langle W_R D\rangle\le C\langle Z\bar D_R\rangle,\qquad
 |\langle W_R(\bar D_r-D)\rangle|
 \le C\lambda\langle Z\bar D_R\rangle .
$$
Combining with (3) proves (1). In particular large gradients of the **unfiltered** velocity have not been controlled in supremum norm.

## 4. Fusion from separated ratios

At each fixed $\lambda$, $C_R(\lambda)$ is an equal-time functional of the tracer-centered increments normalized by $A_R$, under the probability tilt $A_R^5/U^5$. Indeed the two filtered velocities use zero-integral tests, a gradient uses a differentiated kernel and the stress uses central differences. In rescaled coordinates $R$ cancels the derivative. The integrand is homogeneous of degree five. This statement alone does not imply convergence of that statistic.

Suppose now along an inertial sequence with $\epsilon\to0$ these fixed-ratio tilted statistics converge to $C_*(\lambda)$ at least on a sequence of fixed ratios tending to zero. By (1) the oscillation of $b_R$ along the family is at most $2C\lambda^h$ for each such ratio. Hence $b_R$ has a unique limit $b_*\ge0$, and $|C_*(\lambda)-b_*|\le C\lambda^h$ at the tested ratios. On **any** joint path $\lambda\to0$ with $\epsilon\lambda^{2h-2}\to0$,
$$
 \langle W_R\, r\Pi_r\rangle
       =(b_*+o(1))\,\frac rR\,\langle A_R^5\rangle.                 \tag{4}
$$
The factor $r\Pi_r$ is a signed filtered triple of small-scale increments. The outer two factors are increments filtered at $R$. When $b_*>0$ this gives a leading fusion rule. It degenerates to an upper estimate with cancellation if $b_*=0$. For example $h>1/3$ forces the latter since the elementary flux bound gives $|C_R(\lambda)|\le C\lambda^{3h-1}$. No general fifth-order nonzero law follows from stationarity or from unweighted shape symmetry. This argument is for a specific signed flux contraction, not an absolute structure function or the whole multi-point hierarchy.
