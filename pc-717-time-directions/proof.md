# A time-direction obstruction to critical Euler energy loss

Denis Titov · Independent researcher · 14 December 2026

[PC-717](https://openrsi.foundation/openrsi-physics/#commons/p/PC-717) · [AIM 144](https://github.com/MColbrook/AIM/blob/main/problems/144-onsager-endpoint.md) · [Earlier Gaussian stress result for Problem 59](https://github.com/OpenRSI-Foundation/physics-commons/issues/639)

**Partial written result for independent review.** The unrestricted endpoint remains unresolved here. We use the strong continuity into the spatial Hölder norm required in PC-717. The argument does not extend unchanged to a mere uniform-in-time bound in that norm.

## 1. Statements

Let $u$ be a distributional unforced incompressible Euler solution on $[0,T]\times\mathbb T^3$ with
$$
 u\in C([0,T];C^\alpha),\qquad \alpha=1/3.
$$
Use the ordinary (big) spatial Hölder space. Normalize spatial volume to one. Write $M=\max_t[u(t)]_\alpha$, $\eta(t,s)=[u(t)-u(s)]_\alpha$ and $E=\int|u|^2/2$. Define the local defect with the sign convention
$$
 \partial_t(|u|^2/2)+\operatorname{div}((|u|^2/2+p)u)=-D .
$$

**Theorem 1.** The defect has a representative in $C([0,T];L^\infty_x)$ and $E'(t)=-\int D(t,x)\,dx$. For each fixed $t$, at almost every $x$ the following hold. In the inequalities $C$ is independent of $u,t,s,x$.

1. If $u(t,x)=0$, then $D(t,x)=0$.
2. For every $s$ with $u(t,x)\times u(s,x)\ne 0$,
$$
 |D(t,x)|\le C M^2\eta(t,s).                                          \tag{1}
$$
The constant is **independent of the angle**, even for arbitrarily close lines.
3. If $u(t,x)\ne0$ and some unit $e\perp u(t,x)$ satisfies
$$
 \limsup_{r\downarrow0} r^{-\alpha}
 \sup_{|h|\le r}|e\cdot(u(t,x+h)-u(t,x))|=0,                          \tag{2}
$$
then $D(t,x)=0$. The direction $e$ may depend on the point.

**Theorem 2.** If the total energy changes, there are a closed time interval $I$ of positive length, a time $t_0$ in its interior, and a measurable spatial set $A$ of positive volume with the following properties, after discarding a null set.

* On $I\times A$ the velocities are bounded away from zero and
  $u(s,x)=\lambda(s,x)u(t_0,x)$ with $\lambda>0$ uniformly bounded above and below. The fixed line may be different at each point.
* On this cylinder the defect has a fixed sign and magnitude bounded away from zero (using a suitable representative). For each $x\in A$, for every $s\in I$ and every unit vector perpendicular to that fixed line, the limsup in (2) is positive. It can be bounded below by a common positive number on a smaller positive-volume set.
* At $t_0$, the direction map $x\mapsto u(t_0,x)/|u(t_0,x)|$ on $A$ assigns zero volume to each embedded $C^1$ curve on the sphere, and thus to each countable union of such curves.

In particular it suffices for conservation that for every nonempty open time interval the set of points with a nonvanishing velocity confined to a fixed line throughout that interval have zero volume. It also suffices that at a dense set of times the nonzero velocity directions be carried almost everywhere by a countable union of embedded $C^1$ curves. Neither hypothesis is assumed in the question.

## 2. Fixed-time passage for the defect

We recall the parts of the critical commutator argument used below. [Isett, Theorems 1.3, 3.2 and §3A](https://msp.org/apde/2024/17-6/apde-v17-n6-p09-s.pdf) gives critical energy regularity and stability of the local flux. For the vanishing-tail condition see [Cheskidov, Constantin, Friedlander and Shvydkoy, Theorem 3.3](https://arxiv.org/pdf/0704.0759). We need to optimize the smoothing geometry at individual points. Compare [De Rosa and Inversi, Theorems 1.1–1.2 and §2.6](https://arxiv.org/pdf/2307.09189) on kernel optimization, in particular for BV. We provide the limiting argument to specify the quantifiers.

Let $\rho$ be any fixed nonnegative even compactly supported smooth spatial kernel of mass one. Use periodic extension and bars for smoothing at scale $r$. With the derivative index second, put
$$
 C_r=\overline{u\otimes u}-\bar u\otimes\bar u,\qquad
 \Pi_r=-\sum_{i,j} C_{r,ij}\partial_j\bar u_i .
$$
Choose the zero-mean pressure by the periodic Poisson equation, continuous in time into $L^2$ by the bounded order-zero Fourier multiplier applied to $u\otimes u$. The spatially smoothed equation justifies the ordinary smooth energy identity, with extra current $C_r\bar u$ and right side $-\Pi_r$. In distributions $\Pi_r\to D$ since all the local currents converge and $C_r\to0$ uniformly.

Subtracting the center value in the gradient convolution and using increments for the covariance gives
$$
 |\Pi_r|\le C_\rho M^3,\qquad
 \|\Pi_r(t)-\Pi_r(s)\|_\infty\le C_\rho M^2\eta(t,s).                  \tag{3}
$$
Indeed the covariance is quadratic in increments of size $O(Mr^\alpha)$ and the smoothed gradient is $O(Mr^{\alpha-1})$. Change one of the three factors at a time. The exponent $3\alpha-1$ is zero.

For every spatial $L^1$ test the flux pairings are uniformly bounded and equicontinuous in time. First take smooth tests. Every sequence tending to zero has a uniformly convergent subsequence of pairings, and the distributional limit fixes the continuous limit uniquely, including at the endpoints. Density gives convergence for all $L^1$ tests. At each fixed time the limit is a bounded functional on $L^1$, hence an $L^\infty$ class, independent of the fixed kernel. Passing (3) to the limit in duality gives norm continuity in $L^\infty$. This proves the representation and, by spatial integration, the derivative assertion including one-sided derivatives at the endpoints.

We use this consequence repeatedly. At a fixed time, for a fixed kernel,
$$
 |D(t,x)|\le\limsup_{n\to\infty}|\Pi_{1/n}(t,x)|
 \quad\text{for almost every }x .                                      \tag{4}
$$
Test both signs against nonnegative integrable functions and use reverse Fatou with (3). We may take a countable family simultaneously. For boundedly supported kernels with a common support ball, the error in flux from changing kernels is bounded uniformly in $r$ by a constant times their $W^{1,1}$ distance, on sets of bounded $W^{1,1}$ norm. This follows by subtracting the center in each convolution. Hence at a given point outside one null set we can also use rotations of a fixed kernel by approximating them with a countable dense family. We apply this separately at each of countably many aspect ratios.

## 3. Simultaneous tangents and a line of invariance

Fix a spatial point $x$, independently of time, and any sequence $r\downarrow0$. On $\mathbb R^3$ set
$$
 U_r(s,y)=\frac{u(s,x+ry)-u(s,x)}{r^\alpha}.
$$
On compact $y$ sets these are equicontinuous in $(s,y)$, since
$$
 [U_r(s)]_\alpha\le M,\qquad
 [U_r(s)-U_r(t)]_\alpha\le \eta(s,t),\qquad U_r(s,0)=0.
$$
Take a subsequence converging uniformly on every compact cylinder to $U_s(y)$. These **global** seminorm bounds persist on all of $\mathbb R^3$ by testing arbitrary finite pairs of points. The limit is divergence free in $y$.

We claim
$$
 U_s(y+\tau u(s,x))=U_s(y)\quad\text{for all }y,\tau,s .              \tag{5}
$$
To see this, rescale the Euler equation in space alone, writing $u_r=u(s,x+ry)$ and $c(s)=u(s,x)$. Test with compactly supported space-time vector fields solenoidal in $y$ and supported in the interior in time. After multiplying by $r^{1-\alpha}$ in the original equation, rescaling the spatial derivative, and cancelling constant and divergence-free terms, the resulting equation modulo gradients is
$$
 r^{1-\alpha}\partial_s u_r+
 (c(s)\cdot\nabla_y)U_r+r^\alpha\operatorname{div}_y(U_r\otimes U_r)=0
 \quad\text{on solenoidal tests}.
$$
The first term goes to zero after time integration by parts since $u_r$ is bounded. The last goes to zero locally. No derivative of $c$ is used. Testing with spatial curls and using continuity in $s$ shows that at **each** time the distribution $V=(c\cdot\nabla)U_s$ has zero curl. It has zero divergence as well and hence is harmonic.

For clarity, smooth $U_s$ in $y$ with any compact smooth approximate identity at fixed positive width. Its $c$ derivative is a globally bounded harmonic vector field by the increment bound, hence constant. A nonzero constant would force linear growth on a line, impossible since $|U_s(y)|\le M|y|^\alpha$ and $\alpha<1$. Removing the smoothing proves (5).

For a spatial profile $W$ define
$$
 \mathcal F_\rho(W)=-\operatorname{Cov}_\rho(W):
                    \nabla(\rho*W)(0)
$$
where the covariance is for $W(-y)$ under $\rho(y)\,dy$. The flux at the center and scale $r$ equals $\mathcal F_\rho(U_r(t))$ exactly. This uses $3\alpha=1$. Thus every cluster value at that point comes from a simultaneous tangent. For the zero-velocity case, at a density point of the zero set at time $t$, every tangent at that time vanishes. Indeed, on each fixed rescaled ball the zero set becomes dense, by the density theorem and a ball-volume comparison. Uniform Hölder control then suffices. This proves assertion 1 by (4).

## 4. Turning the line, with no inverse-angle cost

Fix $s,t,x$ as in (1), put $W=U_t$, $Z=U_s$, and let $S$ be the plane spanned by $u(t,x)$ and $u(s,x)$. Although a translation $z\in S$ may require two very long line translations, **the size of the increment being compared is held fixed**. Write $\Delta_h W(y)=W(y+h)-W(y)$. For $z=z_t+z_s$ along the respective lines, (5) gives
$$
 \begin{aligned}
 |\Delta_h W(y+z)-\Delta_h W(y)|
 &=|\Delta_h W(y+z_s)-\Delta_h W(y)|\\
 &\le 2\eta(t,s)|h|^\alpha .
 \end{aligned}                                                       \tag{6}
$$
In the second line insert $\Delta_h Z$ at both bases. Its contributions cancel exactly. The estimate is made on the global limiting profiles after taking the spatial limit.

Put $h=z$. With $d(z)=W(y+z)-W(y)$, (6) gives $|d(2z)-2d(z)|\le2\eta |z|^\alpha$. Iteration and $2^{-k}|d(2^kz)|\to0$ yield
$$
 |W(y+z)-W(y)|\le K\eta(t,s)|z|^\alpha\quad(z\in S),
 \qquad K=(1-2^{\alpha-1})^{-1}.                                     \tag{7}
$$

Choose an orthonormal frame with third axis normal to $S$. On the unit ball the oscillation of $W_3$ is at most $C\eta$. To check this take a fixed smooth plane weight $\zeta$ of integral one supported in the unit disk, and form $g(h)=\int\zeta(z)W_3(z,h)\,dz$. By incompressibility,
$$
 g'(h)=\int\nabla\zeta(z)\cdot(W_1,W_2)(z,h)\,dz .
$$
Subtract the value at $(0,h)$ under the integral. By (7) the derivative is bounded by $C\eta$. The difference of $W_3(z,h)$ and $g(h)$ on the unit ball is also at most $C\eta$, proving the assertion.

Use a fixed radial kernel of support in the unit ball. The two gradient columns parallel to $S$ are $O(\eta)$, by (7) and convolution, subtracting the value at the same height on the axis. Their covariance columns are $O(M^2)$. The normal gradient column is $O(M)$ and the normal covariance column is $O(M\eta)$ by the oscillation just proved. Thus $|\mathcal F_\rho(W)|\le CM^2\eta(t,s)$.

Every tangent satisfies this for all admissible $s$, and the right side is independent of the tangent. Taking a subsequence realizing the limsup in (4) proves (1) with one spatial null set per fixed $t$, without any union over $s$. In particular an arbitrarily small turn at arbitrarily close times forces zero defect. If $D$ is nonzero at a point where the estimate holds and $u(t,x)\ne0$, the line is constant locally in time there.

## 5. When one transverse component has smaller increments

Suppose (2) holds. Each tangent $W=U_t$ obeys $e\cdot W=0$ by rescaling on bounded balls. In coordinates with axis 1 along $u(t,x)$ and axis 3 along $e$, (5) gives $\partial_1 W=0$. Incompressibility gives $\partial_2 W_2=0$, so
$$
 W=(W_1(y_2,y_3),W_2(y_3),0).
$$
Use an even product kernel of unit mass with smooth factors supported in $[-1,1]$, of widths $1,1,\epsilon$ in these coordinates. Column 1 of the gradient is zero. Column 3 of the covariance is zero. Column 2 of the gradient is bounded by $CM$ independently of $\epsilon$, since that smoothing width is one. Column 2 of the covariance is bounded by $CM^2\epsilon^\alpha$, since $W_2$ sees only the thin variable. This gives
$$
 |\mathcal F_{\rho_\epsilon}(W)|\le CM^3\epsilon^\alpha .
$$
First fix $\epsilon=2^{-j}$, use (4) with the rotation convention there and the tangent limit, then send $j$ to infinity. This proves assertion 3. There is no exchange of an uncontrolled kernel limit and the spatial blow-up.

## 6. The cylinder necessary for energy change

If $E$ changes, fix an interior $t_0$ with $\int D(t_0)\ne0$. Choose a sign and a positive threshold with a positive-volume set on which the signed defect exceeds that threshold. By assertion 1, restrict to a positive-volume subset on which $|u(t_0,x)|$ has a positive lower bound. By (1) and uniform time continuity of both $u$ and $D$ in their stated norms, choose a single small closed interval $I$ about $t_0$ where

* all velocities on the selected set stay bounded away from zero with positive dot product with their values at $t_0$,
* $CM^2\eta(t_0,s)$ is below the threshold, and
* the change of the defect in $L^\infty$ is less than half the threshold.

The first two conditions force the line to be fixed throughout $I$. Take a common representative of $D$ by choosing values on a countable dense set of times containing $t_0$, deleting a null set for all pairwise norm bounds, then extending by uniform continuity at each remaining point. This gives the claimed signed lower bound throughout $I$.

At $t_0$, assertion 3 implies that every transverse unit direction has positive limsup. This function of the direction is Lipschitz with constant $M$, by the increment bound. Its minimum on the transverse unit circle is positive. It is measurable in $x$, for instance by using locally continuous frames on patches of the unit sphere and countable dense directions and radii. Pass to a positive-volume subset $A$ on which the minimum has a positive lower bound.

For a density point $x$ of $A$, restricting the increments to $x+h\in A$ does not change the limsup, by the dense rescaling argument in §3. One may use points within the closed ball by first shrinking it by any fixed factor below one and then letting that factor increase to one. On $A$, $\lambda(s,y)=|u(s,y)|/|u(t_0,y)|$ is spatially Hölder with a uniform bound. For $e\perp u(t_0,x)$ and $y\in A$,
$$
 e\cdot(u(s,y)-u(s,x))=\lambda(s,y)e\cdot(u(t_0,y)-u(t_0,x)).
$$
This gives the common transverse lower bound throughout $I$.

Finally let a positive-volume subset of $A$ have its directions at $t_0$ on an embedded $C^1$ curve of the sphere. At a density point of that subset take the unit tangent-plane vector perpendicular to the curve tangent. In this direction the increments of the unit directions along the curve are little-o of their Euclidean chord lengths. The chord lengths are $O(r^\alpha)$ by the lower speed bound. Multiplying back by the bounded speeds and using density as above gives (2), a contradiction. Curve charts and singletons can also be treated separately. This proves Theorem 2. The same density argument at an arbitrary fixed time away from stagnation proves the dense-time sufficient criterion in §1.

## 7. What is left

A planar family of spatial tangents in the **argument** of $W$ can still have two independent rough transverse **values**. Section 5 needs a missing transverse component. On a set with a persistent line and both transverse components rough, neither (6) with a turning direction nor that thin-kernel argument is available. The proof does not exclude this configuration or construct a dissipative solution.

See [the explicit rough flow and two-time test](examples.md). The earlier [Problem 59 proof](https://github.com/DTitovAI/physics-commons-research/blob/d91db3965c02fb72ce1bf5163be75488591e75cc/problem-59-gaussian-stress/proof.md) uses the geometry of covariance at a single time. The new use of simultaneous tangents relies on norm continuity in physical time. No Gaussian equality case or conclusion of that earlier work is assumed.
