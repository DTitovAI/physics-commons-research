# A moving-contour criterion for temperature observability

## 1. Result

Use normalized area $dm$ on the square torus of period $2\pi$ and normalized length $d\ell=ds/(2\pi)$ on the label circle. Consider two smooth, mean-zero solutions on the entire real line, each bounded by $B$ in spatial $H^2$, of
$$
 (\partial_t+u\cdot\nabla)u+\nabla p=\nu\Delta u-\mu u+\beta\theta e_z,\qquad
 \nabla\cdot u=0,\qquad
 (\partial_t+u\cdot\nabla)\theta=\kappa\Delta\theta+\gamma u\cdot e_z .
$$
All five parameters are positive. Put $w=u_1-u_2$, $\xi=\theta_1-\theta_2$. All geometric conditions use **only the first temperature**. Form
$$
 S=z-\theta_1/\gamma\bmod 2\pi,\quad g=\nabla S,\quad b=Jg=(-S_z,S_x),\quad
 A=|g|^2,\qquad H=\Delta S .
$$
For a function $v$ let $[v]$ denote the density of $S_*(v\,dm)$ relative to $d\ell$. Write
$$
 (M,P,C,D,E)=[(1,A,A^2,AH,H^2)],\quad
 q=P_s/P,\quad \delta=D/C,\quad V=E-D^2/C,\quad a=C/P,\quad r=1+\kappa/\nu .
$$
Thus $V=[(H-\delta A)^2]$. All coefficients below are evaluated at the current time. Fix a real $m\ge1$, $p=m+1$ and a smooth strictly positive periodic weight $h(s)$ independent of time. Define
$$
 L=m(q-\delta)+r\delta+(\log h)_s,\qquad
 G(t)=\nu\max_s\left(\frac{a L^2}{4m}-\frac{rV}{P}\right).
 \tag{1}
$$

**Theorem.** Suppose on $t\le T$ that $|g|\ge c>0$ and
$$
 \int_v^t (G(\tau)-\mu)\,d\tau\le K-\sigma(t-v)
 \qquad (v<t\le T),\quad K\ge0,\quad \sigma>0 .
 \tag{2}
$$
For any $0<\omega<\sigma$ there are $N_0$ and $C_*$ depending only on the parameters, $B,c,m,h,K,\sigma,\omega$. For every integer $N\ge N_0$ let $\mathcal G_N$ be the regular $N$ by $N$ periodic square grid. Then
$$
 \sup_{t\le T}e^{\omega(t-T)}(\|w(t)\|_2+\|\xi(t)\|_2)
 \le C_* \sup_{j=0,1,\ldots} e^{-\omega j/N}
 \max_{y\in\mathcal G_N}|\xi(y,T-j/N)|.
 \tag{3}
$$
The right side may instead use $\|\Pi_N\xi(T-j/N)\|_2$ with the spatial Fourier projection to $|k|\le N$. In particular, identical temperature histories determine both trajectories in this class. Agreement on the sampled past suffices, by forward uniqueness after $T$. Constants for the mesh are not computed.

The test involves spatial geometry, including cancellation by $V$. It requires no bound on the rate of change of the area distribution. Section 5 gives simpler versions. The condition is sufficient. The all-trajectory question remains open.

## 2. Geometry and a quantitative splitting

We record uniformity details needed for observations that do not agree exactly. For every fixed $k$ all space and time derivatives through order $k$ of each base field are bounded in sup norm by a constant depending on $k,B$ and the parameters. Indeed, after eliminating pressure by Leray projection the nonlinearities are divergences of products. Spatial $H^s$ is an algebra for $s>1$ here. Applying the heat formula from one unit earlier gains half a derivative per step, using the integrable $O(t^{-3/4})$ bound for gain $3/2$ from the differentiated source. Iterate, use the equations for time derivatives, then embed. The same argument for differences gives
$$
 \|(w,\xi)(t)\|_{C^k_{x,z,t}}\le C_k
 \sup_{t-1\le v\le t}(\|w(v)\|_2+\|\xi(v)\|_2).
 \tag{4}
$$
The norm on the left measures derivatives at time $t$. Use finitely many equal subdivisions of that unit interval with successive later starting times. Each product in the difference equation has a uniformly smooth factor, so multiplication is bounded at every required spatial Sobolev order starting at zero. Time derivatives are obtained recursively from the projected equations with extra spatial orders reserved. These arguments use only strictly positive diffusivities.

The regular fibers are connected as in [the original transport argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/bf9b13e7c3d4b51d65d72c731b648d5ca322fdc7/charney/transport.md). Flow by $g/A$ transports fibers, and the permutation of their finitely many components after one turn must be transitive by connectedness. A vertical loop has label degree one. Transporting its points back to the initial fiber produces a path from the initial point to its inverse return, so its component is fixed. On the fiber the integration measure for brackets is $d{\rm length}/(2\pi|g|)$. In particular $P_s=[H]$ by integrating $\nabla\cdot(\eta(S)g)$ for all periodic tests $\eta$.

The bracket maps are uniformly bounded from $C^k$ to $C^k$ for each fixed spatial order, and $M,P,C$ have positive lower bounds. To see uniformity, the class of spatial labels is precompact at every fixed finite order by the above estimates, and its closure retains $|g|\ge c$ and degree. For a fixed limit label, trivialize over finitely many open arcs by flowing one fiber with $g/A$. On smaller arcs covering the circle the same charts work for nearby labels by solving for their new label coordinate along the old flow. The derivative in that direction stays above $1/2$. Smooth Jacobians and inverses are bounded on the smaller charts, including their derivatives by implicit differentiation. A finite cover of the compact closure suffices, using a few extra orders for the charts. Smooth time dependence holds locally by the same construction.

For any solenoidal $w$ put
$$
 e=w\cdot g,\qquad Y=[w\cdot b],\qquad f=Y/P,\qquad w=f(S)b+R .
$$
Then
$$
 \|R(t)\|_{C^2}\le C_0\|e(t)\|_{C^3}.
 \tag{5}
$$
Indeed write $R=e g/A+\rho b$. Since $b$ is solenoidal,
$$
 b\cdot\nabla\rho=-\nabla\cdot(e g/A),\qquad [A\rho]=0 .
$$
In each full-fiber chart $(s,y)$ above, $b\cdot\nabla$ is a nonvanishing smooth multiple of the circle derivative in $y$. Integrate the divided right side from a fixed $y$ and subtract its weighted mean with weight $A$ times the area Jacobian. Periodicity follows from existence of $\rho$. Differentiating this formula up to twice, including label derivatives, proves (5). A bound on the normal component alone in $C^0$ would not justify this step.

## 3. Pressure-free evolution with observation error

Write $U=(u_1+u_2)/2$ and $\mathcal D=\partial_t+U\cdot\nabla$. Subtraction gives
$$
 \mathcal D w+(w\cdot\nabla)U+\nabla\pi=\nu\Delta w-\mu w+\beta\xi e_z,\quad
 e=\gamma^{-1}(\partial_t+u_2\cdot\nabla-\kappa\Delta)\xi,\quad
 \mathcal D S=\kappa H-e/2 .
$$
For a time-independent periodic test $\eta$, the trace-free velocity gradient gives
$$
 \mathcal D(\eta(S)b)=\eta(S)(b\cdot\nabla)U+J\nabla\{\eta(S)(\kappa H-e/2)\}.
$$
Indeed $-J(\nabla U)^T=(\nabla U)J$. Here $(\nabla U)_{ij}=\partial_j U_i$. Differentiate the pairing $\int w\cdot\eta(S)b\,dm=\int\eta Y\,d\ell$. The pressure drops out. The two stretching terms cancel for the tangential part of $w$. With $\zeta=\partial_x w_z-\partial_z w_x$ we have $\int w\cdot J\nabla v=-\int\zeta v$ and $\Delta w=J\nabla\zeta$. Hence, with primes denoting label derivatives and omitted arguments of tests evaluated at $S$,
$$
 \int\eta(Y_t+\mu Y)\,d\ell
 =-\nu\int (f'A+fH)(\eta'A+r\eta H)\,dm +\int\eta F\,d\ell,
 \tag{6}
$$
$$
 F=\left[
 R\cdot(b\cdot\nabla)U-b\cdot(R\cdot\nabla)U+\beta\xi b_z
 +e\zeta/2+\nu\nabla\cdot(g\,\operatorname{curl}R)-\nu rH\operatorname{curl}R
 \right] .
$$
Here $b_z$ denotes the vertical component. For the derivative of the test in the remainder use $A\eta'=g\cdot\nabla(\eta(S))$ and spatial integration by parts. In particular no time derivative of $R$ enters. By (5) and boundedness of the base fields,
$$
 \|F(t)\|_\infty+\|R(t)\|_{C^2}\le C_1 X(t),\qquad
 X(t)=\|\xi(t)\|_{C^5}+\|\partial_t\xi(t)\|_{C^3} ,
 \tag{7}
$$
with spatial norms on the right.

Equation (6) at zero mismatch is the projection in the proposal cited above. The change for nonzero mismatch is to project the actual difference, transporting the label of **one** solution, and estimate its remainder before testing the resulting evolution.

## 4. Dissipation and sampling

Write $d=\delta-q$, $\tau=r\delta+h'/h$. By completing the fiber covariance, the unscaled dissipative integral in (6) is
$$
 \int\left\{ C(f'+\delta f)(\eta'+r\delta\eta)+r V f\eta\right\}\,d\ell .
$$
Use $f=Y/P$. At each fixed time take $\eta=h|Y|^{m-1}Y$ in (6), valid by $C^1$ approximation. Its time dependence is not differentiated in that equation. The integrand above becomes
$$
 h|Y|^{m-1}\left\{
 a m\left(Y'+\frac{md+\tau}{2m}Y\right)^2+
 \left(\frac{rV}{P}-\frac{a(\tau-md)^2}{4m}\right)Y^2
 \right\}.
 \tag{8}
$$
At $m=1$ take the outside zero power as one. In particular the sign in $L=\tau-md$ matters. Defining $Z=(\int h|Y|^p\,d\ell)^{1/p}$, Hölder's inequality gives
$$
 Z'\le (G-\mu)Z+C_2 X .
$$
This holds almost everywhere also at zeros, since the norm is locally Lipschitz and has zero derivative at differentiable zeros. Uniform boundedness of $Z$ and (2) allow the starting time to tend to $-\infty$. Equations (5)–(7), the lower bounds on $h,P$ and $p\ge2$ give
$$
 Z(t)\le C_2 e^K\int_{-\infty}^t e^{-\sigma(t-v)}X(v)\,dv,\qquad
 \|w(t)\|_2\le C_3(Z(t)+X(t)).
 \tag{9}
$$
For the second inequality integrate $P|f|^2$ over the label. Exact observation now proves uniqueness on the past.

To obtain (3), write $D_*$ for its left side, $Q_N$ for the corresponding observation supremum without the prefactor, and $W(t)=e^{\omega(t-T)}$. Equations (9) imply $D_*\le C_4\sup_{t\le T}W(t)X(t)$. All derivatives of fixed order of the difference are bounded by $C_k D_*/W(t)$ by (4). For point observations use a preceding sample within $1/N$ and a grid point within $5/N$. The derivative bounds give
$$
 \sup_{t\le T}W(t)\|\xi(t)\|_2\le C_5(Q_N+N^{-1}D_*).
$$
For projected measurements the same estimate follows from the $H^1$ tail and the time derivative. On every unit space-time slab ending at $t$, the spatial $L^2$ bound gives the corresponding space-time $L^2$ bound with an extra factor $e^\omega /W(t)$. On this fixed cylinder interpolate $L^2$ with $H^{16}$ to $H^8$ and embed into $C^5$ in three variables, up to the boundary. The higher norm is at most $C_6 D_*/W(t)$ by (4). Consequently
$$
 D_*\le C_7 (Q_N+N^{-1}D_*)^{1/2}D_*^{1/2}.
$$
If $D_*>0$, square and absorb for $N\ge 2C_7^2$. This proves the claim. Forward uniqueness follows from the usual difference energy inequality with bounded base gradients.

## 5. Three ways to use the criterion

1. Choose $m=r$, $h=1$. A sufficient pointwise inequality is $a q^2/4\le V/P$. In this case the rate in (2) can be $\mu$. For a fixed shape $P_0(s)>0$, choosing $h=P_0^{-r}$ replaces $q$ by $\partial_s\log(P/P_0)$ in this test. In particular if $P$ is constant in the label, the rate is at least $\mu$ as in the stationary-law calculation. On regular entire trajectories with $M$ uniformly bounded one cannot prescribe a nonconstant fixed shape for $P$ indefinitely with arbitrary time factor. Indeed $M_t=-\kappa P_{ss}$ by testing the scalar equation and $\int P\,d\ell=\int A\,dm\ge1$ by degree. The weight is an estimate, not an existence construction.
2. There is a different test even when $q$ is large. If the relative variance of $A$ **on each contour** obeys
$$
 MC/P^2-1\le \varepsilon,\qquad 0<\varepsilon\le2,
$$
take $h=1,\ m=2r/\varepsilon$. Since $H-\delta A$ is orthogonal to $A$ in the fiber integral, pairing it with $1-PA/C$ gives
$$
 |q-\delta|^2\le (M-P^2/C)V/P^2\le \varepsilon V/C .
$$
Use $(x+y)^2\le2(x^2+y^2)$ in (1). The part from $m(q-\delta)$ is absorbed exactly by $rV/P$, giving
$$
 G(t)\le \frac{(\nu+\kappa)\varepsilon}{4}\max_s\frac{D^2}{CP}
 \le \frac{(\nu+\kappa)\varepsilon}{4}\max_s\frac{E}{P}.
 \tag{10}
$$
Thus an upper time-average bound in (2) on this last cost suffices. If the relative variance vanishes, choose $\varepsilon$ arbitrarily small but positive once, using the uniform bound on $E/P$. There is no limit of observability constants being asserted.
3. One may use the full one-dimensional quadratic form. Replace $G$ by $-\nu$ times the bottom Rayleigh quotient
$$
 \inf_{v\in H^1_{\rm per},\ v\ne0}
 \frac{\int h\left\{4ma(v')^2/p^2+
 \left(a d\tau+rV/P-\frac{(ha(md+\tau))'}{p h}\right)v^2\right\}d\ell}
 {\int h v^2\,d\ell}.
$$
Indeed use $v=|Y|^{p/2}$ and integrate the mixed term by parts before completing the square in (8). The Sobolev chain rule applies also at $p=2$. This cost is at most (1) by the same completion for arbitrary $v$.

**Checks on scope.** On a static geometry $S=z+\alpha\sin z$, $0<|\alpha|<1$, one has $V=0$ and $q=\delta=H/A$. For fixed $m$ and $h=1$ the pointwise cost can exceed any given drag as $|\alpha|\to1$, whereas (10) allows the exponent to change. This geometry illustrates the estimates only. It cannot be the time-independent label of an entire solution with that nonconstant $P$. On an actual solution, take $u=(0,v_0\sin nx)$ and $\theta=\gamma v_0\sin(nx)/(\kappa n^2)$ at $\beta\gamma=\kappa n^2(\nu n^2+\mu)$. Then $P$ is constant in the label, $|g|\ge1$, and item 1 works at arbitrary amplitude. This example also satisfies the earlier stationary-law result.

Neither the derivative bounds nor (10) establish the new criterion on every bounded trajectory. In particular the proof loses control of (5) at critical levels. The examples do not prove a separation of the classes of actual solutions covered by the two submissions.

## 6. Intermittent geometry, including episodes with critical levels

There is no need for the regular foliation to persist forever. The following separate sufficient condition also gives (3). Use $m=1$ and fix $h$. Take $L_B\ge0$ bounding $\|\nabla U\|_\infty$ in operator norm on the bounded class as in Section 2. One may use any certified upper bound for the chosen pair instead. Choose a block length $l>0$. In **each** block $[a,a+l]$ of the partition going backwards from $T$, suppose there is one interval $[b_0,b_1]$ on which $|g|\ge c$. Outside this interval impose no contour hypothesis. Suppose, for some $\lambda_*>0$ independent of block,
$$
 \frac12\log\frac{\max_s h(s)P(s,b_0)}{\min_s h(s)P(s,b_1)}
 +\int_{b_0}^{b_1}(G-\mu)\,dt
 +(L_B-\mu-\nu)(l-b_1+b_0)\le -\lambda_* l .
 \tag{11}
$$
The Rayleigh version of $G$ is allowed. All quantities involving $P$ or the contour equation are taken only on the regular interval. Then (3) holds with $0<\omega<\lambda_*$, and constants depending also on the block data. This variant allows arbitrary temporal oscillation on the rest of a block subject to the stated balance.

Indeed write $d_2=\|w\|_2$. At entry, fiber Cauchy–Schwarz gives $|Y|^2\le P[|w|^2]$, hence $Z\le(\max hP)^{1/2}d_2$. At exit, (5)–(7) give $d_2\le(\min hP)^{-1/2}Z+C_1 X$. Between these endpoints use the differential inequality for $Z$. On the remaining pieces the ordinary velocity energy estimate gives
$$
 d_2'\le (L_B-\mu-\nu)d_2+\beta\|\xi\|_2 ,
$$
using the first nonzero eigenvalue one and the zero spatial mean. All forcing constants are uniform since the regular parts have a fixed lower gradient bound and length at most $l$. Thus
$$
 d_2(a+l)\le e^{-\lambda_* l}d_2(a)+C_l\sup_{[a,a+l]} X .
$$
Multiplying by $W(a+l)$ and summing back to the infinite past costs a geometric series with ratio $e^{-(\lambda_*-\omega)l}$. Use the ordinary estimate for times inside a block from its left endpoint. This proves $D_*\le C\sup WX$ and the sampling proof in Section 4 is unchanged.

The endpoint factors in (11) are essential for this argument. Averaging the regular-time rate over only the good portions and discarding the other times would not prove uniqueness. There is no proof here of recurrent regular windows satisfying (11) for arbitrary trajectories.
