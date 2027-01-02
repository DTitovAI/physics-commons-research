# Time scheduling of planar stirring attains the enstrophy exponent

## 1. Claim and reduction

For every fixed horizontal period $L>0$, in the strip $\Omega=(\mathbb R/L\mathbb Z)\times(0,1)$ of PC-4395,
$$
 c_L P^{1/3}\ \le Q(P)\le C P^{1/3}
$$
for all sufficiently large $P$. The lower bound uses prescribed, bounded, time-periodic, no-slip, planar divergence-free velocities. Both the velocity bound and the period may depend on $P$. No momentum equation or cost of acceleration is imposed.

Write $w=u_z$ for the **vertical component**, $D_t=\partial_t+u\cdot\nabla$, $\theta=T-(1-z)$. Brackets denote averages over space and a period, or over a specified time interval with the same spatial normalization. Then $\theta$ has zero wall values, $D_t\theta-\Delta\theta=w$, and
$$
 \langle|\nabla T|^2\rangle=1+\langle|\nabla\theta|^2\rangle.
$$
One may start with $0\le T\le1$. Differences of two solutions have zero wall data, decay exponentially in spatial $L^2$ by the energy identity and Poincaré inequality, and have finite integrated squared gradient for any finite initial $L^2$ difference. Hence the long-time mean in question is independent of such transients.

For clarity, the standard upper bound follows by testing with $\theta$. Over time $[0,R]$ the flux equals $1+\langle wT\rangle_R+O(1/R)$, since $w$ has zero horizontal mean at each height. The time and horizontal average of $wT-\partial_zT$ varies by at most $1/R$ between heights, by the heat equation and $0\le T\le1$. Average it over $0<z<b$. The diffusive contribution is at most $1/b$, and $|w(x,z,t)|\le\sqrt z\,\|\partial_z w(x,\cdot,t)\|_{L^2(0,b)}$ there. Thus the limsup is at most $1/b+C\sqrt{bP}$. Use $b=P^{-1/3}$.

For a periodic drift used below the period map is a strict contraction in $L^2$ for differences, so use its periodic temperature. At each fixed depth the bounded divergence-free drift is measurable in time. In a spatial Dirichlet Galerkin approximation the transport term is skew on the zero-wall space. On every finite interval, testing by $\theta$ and using Poincaré gives uniform $L^\infty_t L^2_x$ and $L^2_t H^1_{0,x}$ bounds. In the dual space, $\|\partial_t\theta\|_{H^{-1}}\le C(\|\nabla\theta\|_2+\|u\|_\infty\|\theta\|_2+\|w\|_2)$, using projection onto Laplace modes. Weak convergence suffices in the linear equation with fixed drift. The energy-space solution is continuous into $L^2_x$ and has the energy identity by time averaging. This justifies the period map and the tests below, with no boundary term at a jump time. If $q$ is any continuous, piecewise smooth periodic test field with zero trace and $D_t q=\operatorname{div}G$ (spatial divergence), then
$$
 \langle wq\rangle
 =\langle\nabla\theta\cdot\nabla q\rangle-\langle\theta D_t q\rangle
 =\langle\nabla\theta\cdot(\nabla q+G)\rangle .
$$
There is no boundary requirement on $G$ because $\theta=0$ there. Cauchy–Schwarz yields
$$
 \langle|\nabla T|^2\rangle-1
 \ \ge\ \frac{\langle wq\rangle^2}{2\langle|\nabla q|^2+|G|^2\rangle}. \tag{1}
$$
This test is in the spirit of the variational approach of Doering and Tobasco [1]. In particular the field being moved below is a test field. The temperature itself solves the original equation.

Set $s=t/\delta$ and $u(x,z,t)=v(x,z,s)/\delta$. We construct $v,q,F$ periodic in $s$, with $v$ divergence-free and zero near the walls, satisfying
$$
 q_s+v\cdot\nabla q=\operatorname{div}F,\quad
 \langle v_z q\rangle\ge c,\quad
 \langle|\nabla v|^2+|\nabla q|^2\rangle\le C_L/\delta,\quad
 \langle |F|^2\rangle\le C_L\delta . \tag{2}
$$
Here $v_z$ also denotes a component. All constants below are independent of the number of scales. The mechanism is to keep the test field on separated translating squares, changing its shape only while stationary. Two pairs arrive at different times. Their final approach must slow down, and the loss of mass in each edge strip must be compensated locally.

## 2. Profiles and ordinary translations

Fix an integer $M\ge1$ large enough that $H=L/(32M)\le1/256$. Take $N\ge1$, $h_j=2^{j-N}H$ for $0\le j\le N$, $\delta=h_0$, and
$$
 w_h=\tfrac1{64}\sqrt{\delta h}.
$$
In this section $w_h$ is a width. On an interval of length $h$ centered at zero use the even smooth cutoff $f_h$. Let its value at inward distance $d$ from either end be $\eta(d/w_h)$, where $\eta=0$ on $(-\infty,1]$, $\eta=1$ on $[3,\infty)$, $\eta\ge0$, and $\int_0^3\eta=3$. Take a smooth step from zero to one on $[1,2]$ and restore the missing integral with a nonnegative smooth bump in $(2,3)$. Extend by zero outside the interval. The overshoot is allowed in (1).

The square profile $f_h(x)f_h(z)$ translated to a center $C$ has integral $h^2$, first moment $h^2 C$ in local coordinates, bounded amplitude, and integrated squared gradient at most $C_*h/w_h$. Its support has coordinate halfwidth at most $h/2-w_h$. For a rigid translation of velocity $V=C'(s)$ take
$$
 v=(\partial_z\psi,-\partial_x\psi),\qquad
 \psi=[V_x(z-C_z)-V_z(x-C_x)]\chi(x-C_x)\chi(z-C_z).
$$
Normally $\chi$ equals one on $[-h/2,h/2]$, vanishes outside $(-h,h)$, and has derivatives of orders $k=1,2$ bounded by $C_* h^{-k}$. Then $v=V$ on the profile and $\int|\nabla v|^2\le C_*|V|^2$. A stationary profile needs no drift. Use sums of these stream functions with disjoint working squares, with the smaller, variable cutoffs specified in Section 4 during approach. Translation contributes zero to the left side of the first equation in (2).

## 3. A repeating schedule

Put $Z_0=8\delta$, $Z_j=Z_{j-1}+32h_j$ and $\tau_0=0$, $\tau_j=\tau_{j-1}+3h_j/4$. Thus $Z_N<64H$. Partition horizontally into cells of width $32h_j$ with left endpoints integer multiples of this width. The outgoing centers lie on the cell midlines. All counts are integral on the torus. Level $j\ge1$ uses the slab $[Z_{j-1},Z_j]$.

At each interface $Z_j$, a square of side $h_j$ crosses upwards at the cell midline at times $s_*=\tau_j+n h_j$, $n\in\mathbb Z$. During $[s_*-h_j/32,s_*+h_j/32]$ its center moves linearly from $Z_j-3h_j$ to $Z_j+3h_j$. Count this crossing just once across the two adjacent slabs.

At the bottom, before each such crossing at level zero, ramp the amplitude of a stationary $\delta$ profile at height $5\delta$ from 0 to 1 during $[s_*-\delta/2,s_*-\delta/4]$ and hold until the crossing starts. Use linear ramps throughout.

For a merging cell of side $32h$ with $h=h_j$, use coordinates in units of $h$, centered horizontally with vertical origin at $Z_{j-1}$. Write $r=(s-\tau_{j-1})/h$ modulo 1. The two incoming columns have abscissas $\pm8$. The arriving pairs, each square of side $1/2$ in these units, cross at phases 0 and $1/2$, each for half-duration $1/64$.

* Move the first centers vertically from $y=3/2$ to $20$ during $[1/64,1/4]$, then park. Move the second from $3/2$ to $12$ during $[33/64,9/16]$. These and all ordinary motions are linear.
* During $[9/16,10/16]$ the four centers are at all combinations
$$
 X=\pm(1/4+31\lambda/4),\qquad Y=16\pm(1/4+15\lambda/4).
$$
Here $\lambda$ decreases from 1 to 0 according to Section 4.
* At rest on $[20/32,21/32]$, interpolate linearly between the sum of the four final profiles and a single profile of side 1 centered at $(0,16)$. The nominal half-size squares tile it at $\lambda=0$.
* Move the parent to $(0,29)$ during $[21/32,23/32]$. The outgoing crossing then runs from $23/32$ to $25/32$. The next incoming crossing starts at $63/64$.

In the central gap continue each $H$ packet along its column from $Z_N+3H$ at $s_*+H/32$ to $1-Z_N-3H$ at $s_*+H/2-H/32$. This is a positive distance traversed at speed bounded in terms of $L$ and the fixed $M$. For the top use the bottom schedule reflected by $z\mapsto1-z$ and reversed by $s\mapsto2\tau_N+H/2-s$. Thus the reflected crossing at the top of the gap has center time $s_*+H/2$ up to an integral period. Reflect the profiles and use the velocities of the reflected, time-reversed paths. All schedules agree and have common period $H$.

Here are separation details. During ordinary moves a child has working halfwidth $1/2$ in its receiving cell. Before the approach the two columns are 16 apart, and whenever both rows are present their vertical separation is at least 8. After interpolation the parent works alone. Ordinary motions outside crossings stay inside their own slabs, with clearance at the input at least $3/2-1/2=1$ and at the output at least $3-1=2$ in cell units. A crossing reaches at most four passing side lengths to either side of its interface. Its donating cell contains no other packet then. In the receiving cell this reaches at most height 2, and any earlier resident row is parked at 20. Other simultaneous arrivals use the separated columns. At the walls the crossing reaches no closer than $4\delta$ and there is only one birth per column per period $\delta$. The central transit and the two end crossings use disjoint time intervals in each column and finish before the next transit. No profile interacts with a foreign drift. The variable squares in Section 4 stay strictly inside the cell.

For fixed $N$ there are finitely many pieces per period. At changes of motion $q$ is continuous and piecewise Lipschitz in time. The bounded drift may jump in time. Its time derivative never enters the constraints or (1).

## 4. Cost of closing the gaps

Use dimensionless coordinates of the merging cell. Set $\epsilon=w_{h/2}/h$. For each moving child let the product cutoff equal one within coordinate halfwidth $1/4-\epsilon$ and vanish by halfwidth $1/4-\epsilon/2+\lambda/2$. Its transition width is $(\epsilon+\lambda)/2$. The two center separations are $1/2+31\lambda/2$ and $1/2+15\lambda/2$, each strictly larger than twice the cutoff halfwidth even at the end. The working halfwidth is at most $3/4$ and the centers range within $[-8,8]\times[12,20]$.

Write $b=\epsilon+\lambda$. Derivatives of the cutoffs of orders 1 and 2 are $O(b^{-1})$ and $O(b^{-2})$ on strips of combined area $O(b)$. The affine stream function factor and its first derivatives are bounded by $C_*|\lambda'|$, with prime denoting differentiation in $r$. Its second derivatives are zero. Hence the spatial integral of the square of the stream function Hessian is at most $C_*|\lambda'|^2 b^{-3}$. This bound is unchanged on returning to physical length $h$ and fast-time interval length $h$ since physical fast velocity is unchanged, and the spatial integral of squared velocity gradients is scale invariant in two dimensions.

Let
$$
 I=\int_0^1(\epsilon+y)^{-3/2}\,dy,\qquad
 -\lambda'=16I(\epsilon+\lambda)^{3/2}.
$$
The travel time in $r$ is exactly $1/16$. Thus
$$
 \int_{9/16}^{10/16}\frac{|\lambda'|^2}{(\epsilon+\lambda)^3}\,dr
 =16 I^2\le64/\epsilon .
$$
This is the integrated charge per cell averaged over a full cycle. A constant approach speed in this estimate would cost order $\epsilon^{-2}$. Speeds are finite at each fixed $N$.

Ordinary motions and crossings cost $O(1)$ per cell on average, allowing an $L$-dependent constant for central transit. Each cell has only a bounded number of profiles at a time. Interpolation costs at most the sum of the two endpoint gradient energies up to an absolute factor. With $1/(32h)$ cells per unit horizontal length, the level contribution to the two gradient averages is bounded by
$$
 \frac{C_L}{h}\left(1+\frac h{w_{h/2}}+\frac h{w_h}\right)
 \le \frac{C_L}{\sqrt{\delta h}} .
$$
The wall level costs $O(1/\delta)$ and the central transit satisfies the same estimate as level $H$. The geometric series is $O_L(1/\delta)$.

## 5. Changing shape at rest

Use physical lengths at a merger and local coordinates centered on the parent. Write $f=f_h$ and $g(y)=f_{h/2}(y-h/4)+f_{h/2}(y+h/4)$. The children together have profile $g(x)g(z)$. Put
$$
 B(y)=\int_{-\infty}^{y}(f-g)(t)\,dt .
$$
Each original edge strip separately has the same integral as the corresponding sharp interval restricted to that strip. Apply this to $f$ and the two terms of $g$ relative to the sharp tiling. Thus $B$ vanishes except within $3w_h$ of $-h/2,0,h/2$, and $|B|\le C_* w_h$. For a ramp fraction $\alpha(s)$ define
$$
 F=\alpha'(s)\big(B(x)f(z),\,g(x)B(z)\big).
$$
Its divergence is $\alpha'(ff-gg)$ in tensor notation. This is precisely the material derivative of $q$ on that square, where the drift is zero. Because $|\alpha'|\le32/h$,
$$
 \int |F|^2\le C_* h^{-2}w_h^3 h=C_*w_h^3/h .
$$
Per unit horizontal length the contribution is at most $C_* w_h^3/h^2\le C_*\delta\sqrt{\delta/h}$. The sum is $O(\delta)$, including reversed mergers at the top with the appropriate sign of the ramp.

At birth take $F_x=0$ and $F_z(x,z,s)=-\int_z^{8\delta}q_s(x,y,s)\,dy$ in the birth slab for the ramping profile only. This is bounded by an absolute constant since $|q_s|\le C_*/\delta$ there. It vanishes at the inner edge, so extension by zero gives the required divergence. Use the analogous primitive from the inner edge at death. The squared cost of both wall strips together is $O(\delta)$. No other terms occur. In particular no measure is created at a change of velocity, by time continuity of $q$. This proves the last bound in (2).

## 6. Transport and conclusion

By integration by parts and time periodicity,
$$
 \langle v_z q\rangle=-\langle z(q_s+v\cdot\nabla q)\rangle .
$$
Every stationary change of shape has zero integrated vertical first-moment change because the old and new profiles are centered and have equal mass. Rigid motions have zero material derivative. Each birth adds mass $\delta^2$ at mean height $5\delta$ and each death removes it at $1-5\delta$. There are $1/(32\delta)$ columns per unit length and one event of each type per column per $\delta$ in $s$. Consequently
$$
 \langle v_z q\rangle=\frac{1-10\delta}{32}.
$$
Together with Sections 4 and 5 this proves (2). In physical time use $G=F/\delta$ in (1). Its denominator is $O_L(1/\delta)$ and its numerator is bounded below by $c/\delta^2$. Thus the flux is at least $c_L/\delta$ and the enstrophy is at most $C_L/\delta^3$. For large $P$ choose the finest dyadic $\delta$ with $C_L/\delta^3\le P$. Failure at $\delta/2$ gives the asserted lower bound for every such $P$.

The drift can also be taken smooth in time. At fixed depth average $v$ with a smooth periodic time mollifier of sufficiently small width to get $v^*$ with $\langle|v^*-v|^2\rangle^{1/2}\le\sqrt\delta$. For example, in normalized space-time $L^2$, choose a periodic step function in time $b$ with spatial $L^2$ values and $\|v-b\|_2\le\sqrt\delta/4$. Write $J$ for its number of jumps per period $T_0$ and $M$ for its maximum spatial norm. For a shift of size at most $a\le T_0$ the difference of two translates (one unshifted) of $b$ has norm at most $2M\sqrt{Ja/T_0}$. It thus suffices to use a nonnegative unit-integral kernel supported in $[-a,a]$ with $16M^2Ja\le\delta T_0$, by the triangle inequality. This preserves the boundary conditions and incompressibility, and cannot increase the integrated squared gradient. Keep $q$ and use $F^*=F+(v^*-v)q$. The divergence identity still holds. The uniform amplitude bound on $q$ gives an $O(\delta)$ squared cost for the correction and an $O(\sqrt\delta)$ change of the numerator's mean current in (2). This preserves the result for all sufficiently large budgets. No uniform lower bound on the smoothing width is needed.

The construction uses time to admit successive rows through the same planar columns. Return flow is generated by the surrounding stream function cutoffs. The result concerns order in $P$, with no assertion of a best prefactor, a steady-flow bound of the same order from below, or a buoyancy-driven realization.

## Sources

1. C. R. Doering and I. Tobasco, [On the optimal design of wall-to-wall heat transport](https://arxiv.org/abs/1712.08945), variational approach and planar branching with logarithmic loss.
2. A. Kumar, [Three dimensional branching pipe flows for optimal scalar transport between walls](https://arxiv.org/abs/2205.03367), sharp three-dimensional construction and question about planar flows.
3. A. N. Souza, I. Tobasco and C. R. Doering, [Wall-to-wall optimal transport in two dimensions](https://arxiv.org/abs/1908.02896).
4. S. Alben, X. Wang and N. Vuong, [Enhancing wall-to-wall heat transport with unsteady flow perturbations](https://doi.org/10.1017/jfm.2025.10931).
