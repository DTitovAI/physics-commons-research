# Uniqueness at spatial Hölder exponent 1/3, and at 1/4 with two entropy tests

**PC-2731 · Denis Titov · Independent researcher**

## The result and its scope

Take $u_t+f(u)_x=0$ on $[0,T]\times\mathbb T$, $T>0$, with two unknowns. Suppose $f$ is $C^4$ near a constant state, with real simple characteristic speeds, both genuinely nonlinear there. There is a small ball about that state on which the following assertions hold for **continuous distributional solutions**.

1. There is at most one such solution with prescribed initial data and uniformly spatially $C^{1/3}$ regularity. No entropy inequality or vanishing small-scale seminorm is required.
2. The same holds for uniformly spatially $C^{1/4}$ solutions if two specified $C^3$ entropy pairs have locally finite signed measure productions in the interior and their density Hessians are linearly independent at the reference state. Shrink the ball for the chosen pair. In particular two convex entropy inequalities with this independence suffice. Such pairs with strictly convex densities exist locally.

In either class the solution conserves all local $C^3$ entropy pairs, is spatially Lipschitz on compact interior time strips, and has a continuous BV initial profile. Uniqueness even holds between the two classes. We prove uniqueness among competitors in these classes. We do not require existence, assert uniqueness among all weak competitors, or identify the sharp lower threshold. In particular this does not settle the single-entropy question below $1/3$.

The new steps relative to [the earlier PC-2732 argument](https://github.com/OpenRSI-Foundation/physics-commons/issues/895) are a common entropy defect of finite order without a sign assumption, a fourth-order cancellation with two tests, and elimination of both third and second derivatives on the moving levels. We include the transport and uniqueness arguments to specify the regularity used.

## 1. A common defect at the critical exponents

All state derivatives use conserved variables unless specified. An entropy pair $(P,Q)$ satisfies $DQ=DP\,Df$. Write $A=Df$, $H_P=D^2P$, and $\mathcal D(P)=\partial_t P(u)+\partial_x Q(u)$. The symmetric form $H_P$ symmetrizes $A$, by the flux identity and equality of mixed derivatives. It is diagonal on the right eigenvectors of $A$. This space of forms has dimension two.

We first show the following representation on the small ball. With one common locally finite positive measure $\nu$ in spacetime, the productions have densities
$$
 \mathcal D(P)=L_{t,x}\big(D^2P(u),D^3P(u)\big)\,\nu . \tag{1}
$$
Here $L$ is a measurable locally bounded linear functional on the indicated jets. At $1/3$ only the Hessian is needed. In particular there is a common version which can be evaluated on smoothly varying families at variable state levels.

Let $v=u^\epsilon$ denote convolution only in space by a fixed smooth nonnegative unit-mass mollifier of radius $\epsilon$. Put $R=f(v)-f(u)^\epsilon$. For spatial exponent $\alpha$, uniformly on compact time strips,
$$
 v_t+A(v)v_x=R_x,\qquad
 |v_x|+|v_t|=O(\epsilon^{\alpha-1}),\quad
 |R|=O(\epsilon^{2\alpha}),\quad |R_x|=O(\epsilon^{2\alpha-1}).
$$
The time derivative is continuous by the convolution of the equation. For $R_x$ subtract the constant and linear Taylor terms at $v$ under the differentiated convolution kernel. The chain rule at $v$ gives
$$
 \partial_t P(v)+\partial_x Q(v)=
 \partial_x(DP(v)R)-H_P(v)[v_x,R]. \tag{2}
$$
At $\alpha=1/3$ the tensor $v_x\otimes R$ is bounded in $L^\infty$. Take a weak-star limit along one sequence, locally by exhaustion. The divergence term on the right tends to zero in distributions. Uniform convergence of $v$ proves (1) for every pair with the same sequence and Lebesgue measure.

**Two specified tests.** Denote their pairs by $(P_i,Q_i)$, Hessians by $H_i$, and productions by $\mu_i$, $i=1,2$. Write $H_P=\sum c_i H_i$ with $C^1$ state coefficients, using the independent Hessians. For instance invert the two-by-two Gram matrix in the space of symmetric forms. The coefficients depend linearly on $D^2P$ and their derivatives depend linearly on $D^2P,D^3P$ at the state. The tensor
$$
 \mathcal T(a,b,c)=\sum_i Dc_i[a] H_i[b,c]
$$
is fully symmetric, by differentiating the Hessian identity and subtracting the symmetric tensors $\sum c_i D^3P_i$. Since its last two slots are diagonal in the eigenbasis, only the two pure components can survive. In particular
$\mathcal T(Aa,b,c)=\mathcal T(a,Ab,c)$.

Define
$$
 a_i=P_i(v)-P_i(u)^\epsilon,\qquad
 b_i=Q_i(v)-Q_i(u)^\epsilon-DP_i(v)R .
$$
From (2),
$$
 -H_i(v)[v_x,R]=\mu_i^\epsilon+\partial_t a_i+\partial_x b_i. \tag{3}
$$
In products with these measures one can use $C^1$ tests by approximation. Write $V$ for the spatial mollifier average of $(u-v)\otimes(u-v)$ about its mean $v(t,x)$, held fixed in each average. Taylor expansion gives
$$
 a_i=-H_i(v):V/2+e_i,\quad b_i=-(H_i(v)A(v)):V/2+d_i,\quad
 |e_i|+|d_i|\le C\epsilon^{3\alpha}.
$$
Indeed the term $DP_i D^2f$ in $D^2Q_i$ cancels against the correction involving $R$.

Multiply (3) by $c_i(v)$ and sum. The measure terms tend to $\sum c_i(u)\mu_i$. Divergences of the products $c_i a_i,c_i b_i$ tend to zero. The remaining terms are
$$
 -\sum_i (Dc_i[v_t]a_i+Dc_i[v_x]b_i)
 =\tfrac12\mathcal T(R_x,\cdot,\cdot):V
 -\sum_i (Dc_i[v_t]e_i+Dc_i[v_x]d_i). \tag{4}
$$
All state coefficients on the right are evaluated at $v$. The replacement of $v_t$ by $R_x$ inside the combined expression is exactly the slot symmetry above. The right side is $O(\epsilon^{4\alpha-1})$. At the endpoint $1/4$ write it as $\sum_i Dc_i(v)[W_i^\epsilon]$, where
$$
 W_i^\epsilon=\tfrac12 R_x(H_i(v):V)-v_t e_i-v_x d_i .
$$
The two bounded vector fields are independent of $P$. Extract common weak-star limits and use (2). This gives (1) with $\nu=dt\,dx+\sum_i|\mu_i|$. In particular the endpoint argument never assumes that a bounded commutator tends to zero.

## 2. Level entropy pairs with three derivatives

Use $C^3$ Riemann coordinates $(w,z)$ centered at the reference state, constructed by straightening the two $C^3$ right eigenvector fields separately. Write $U(w,z)$ for the state and $\lambda,\sigma$ for the speeds in the $U_w,U_z$ directions. Work on a small common rectangle whose image contains the final ball. Both $\lambda_w$ and $\sigma_z$ are bounded away from zero after shrinking. The equations for an entropy in these coordinates are
$$
 Q_w=\lambda P_w,\quad Q_z=\sigma P_z,\quad P_{wz}=A_1P_w+A_2P_z,
 \quad A_1=-\lambda_z/(\lambda-\sigma),\quad A_2=\sigma_w/(\lambda-\sigma).
$$
For each interior level $s$ use data $P(s,z)=0$, $P(w,0)=(w-s)^r/r!$, $r=1,2,3$. Denote the solution by $P^r_s$, and normalize $Q^r_s=0$ on $w=s$. Use also the analogous $z$ family.

Here are details of regularity. The two first derivatives $p,q$ are the fixed point of
$$
 p=(w-s)^{r-1}/(r-1)!+\int_0^z (A_1p+A_2q)(w,\zeta)\,d\zeta,\qquad
 q=\int_s^w (A_1p+A_2q)(\xi,z)\,d\xi .
$$
This is a contraction on continuous pairs on a sufficiently small rectangle. The common $p_z=q_w$ is the integrand. Derivatives $p_w,q_z$ solve separate linear Volterra equations, as do $p_{ww},q_{zz}$ after the mixed derivatives are obtained from the integrand. Differentiation follows also by difference quotients with the same contraction bounds. The coefficients are $C^2$. Thus the densities and fluxes are $C^3$, continuously in $s$ in that norm. Translating the first coordinate by $s$ in the integral equations gives $C^1$ parameter dependence through state order two on smaller rectangles. On the level all derivatives of $P^r_s$ of order below $r$ vanish. Its order-$r$ tensor equals a positive multiple of $(dw)^{\otimes r}$ there. Indeed the pure $w$ derivatives of successive orders on the line solve the scalar linear equation in $z$ with coefficient $A_1$ once all lower derivatives vanish. The initial values are zero up to order $r-1$ and one at order $r$. All mixed entries at order $r$ vanish by the equation and the zero data. This leading tensor statement is unchanged by returning to conserved variables.

For $r=2,3$ the exact parameter derivative of each pair is the negative of the preceding pair, by the differentiated boundary data and uniqueness. This gives differentiation even in the $C^3$ state norm by integrating that identity. For $E_s=P^1_s$ the sign is that of $w-s$, with simple zero throughout a small common rectangle. The pair $(R_s,S_s)=-\partial_s(P^1_s,Q^1_s)$ has $R_s>0$ uniformly and $S_s=\lambda R_s$ on the level. These properties follow at the center from the data and on the level by differentiating the zeros. Two strictly convex independent tests are obtained from positive combinations with weights $(1,1)$ and $(1,2)$ of the two quadratic families at their central levels, by continuity on a smaller ball.

## 3. Signed restriction in one space dimension

We give the transport fact used in [PC-2732, #895](https://github.com/OpenRSI-Foundation/physics-commons/issues/895). Let $e,b$ be continuous, $b$ bounded, with signed locally finite measure $m=\partial_t e+\partial_x(be)$ and $|m|(\{e=0\})=0$. Then
$$
 \partial_t e_++\partial_x(be_+)={\bf1}_{e>0}m . \tag{5}
$$
All arguments can be made on the periodic lift with tests supported in the interior time strip.

A continuous planar field with measure divergence has zero divergence measure on any Lipschitz graph over time. To see this, test by a smooth weight times a shrinking tent normal to the graph in the spatial direction. The two opposite spatial slopes and their time factors cancel on the common limiting values of the field by uniform continuity and the graph's bounded slope. The undifferentiated part tends to zero in area. For each fixed width, Lipschitz tests follow by smoothing with bounded first derivatives and passing to the limit. This proves zero signed restriction against every weight, hence also zero total variation there. The same applies to horizontal time slices. Consequently the flux balance on an interval swept between two ordered Lipschitz paths holds by smoothing the two Heaviside boundaries and a time cutoff. For paths solving $\dot x=b(t,x)$ the side fluxes of the field $(\varphi e,\varphi be)$ vanish, even when the paths touch.

Take a nonnegative compactly supported smooth test $\varphi$ and write $I(t)=\int\varphi e_+\,dx$, $g=\varphi m+e(\varphi_t+b\varphi_x)\,dt\,dx$. On a short step $[t_0,t_1]$ choose finitely many disjoint closed intervals in $\{e(t_1,\cdot)>0\}$. Trace all endpoints backward by continuous-velocity existence and sort the paths pointwise. Order statistics still solve the ODE because paths at contact have the same derivative. Pair in order to sweep a region $D$ with disjoint interval interiors. Flux balance bounds the selected terminal integral by $I(t_0)+\int_D dg$, since the initial integral is signed.

Partition time with mesh $h$, starting and ending outside the test support. For fixed $\xi>0$, cover the terminal set $e\ge\xi$ on a compact spatial interval containing the support, with a margin $2(1+\|b\|_\infty)h$, using intervals as above. This is possible for small $h$ by uniform continuity on a slightly larger compact domain. Add intervals so the total omitted positive terminal integral summed over steps is arbitrarily small. Within the support of $g$, every point with $e\ge2\xi$ lies in the corresponding $D$ by the endpoint speed bound. Conversely $D$ there lies in $e\ge-\xi$ by uniform continuity since each point is within $\|b\|_\infty h$ spatially of the terminal interval. Summing and telescoping gives
$0\le \int_{\{e>0\}} dg+|g|(\{|e|\le2\xi\})$.
Let $\xi$ decrease to zero and reverse time with the velocity sign reversed to obtain equality $\int_{\{e>0\}}dg=0$. This proves (5).

## 4. Elimination of the common defect

For almost every $s$, $\nu(\{w=s\})=0$ by exhaustion. Set $\chi_s={\bf1}_{w>s}$. For any of the pairs above vanishing on that line,
$$
 \operatorname{div}(\chi_s(P,Q))=\chi_s\mathcal D(P) . \tag{6}
$$
Here and below the fields are evaluated on $u$. Apply (5) first to $E_s$ with velocity $Q^1_s/E_s$, then to $E_s+\theta P$ with the corresponding flux divided by that density. For small $\theta$ the sign is unchanged and the quotient extends continuously across the line by the simple zero. Subtract and divide by $\theta$. Hypotheses on the divergence follow from (1).

For $r=3$ and $r=2$ differentiate (6) for $P^r_s$ in parameter distributions. On the left the moving boundary adds zero because the pair vanishes there. The terms with the differentiated pair cancel by (6) for the preceding pair. On the right, the remaining term is the measure on $s=w(t,x)$ with coefficient
$$
 -L_{t,x}\big(D^2P^r_{w(t,x)}(u),D^3P^r_{w(t,x)}(u)\big)\,\nu .
$$
Thus these coefficients vanish $\nu$-almost everywhere. The differentiation uses just (1), continuity and differentiability of the family of jets, and Fubini on compact subsets. One can test against a parameter cutoff equal to one on the whole attained range. Repeat for $z$.

At a fixed state, any entropy Hessian is a linear combination of the two quadratic Hessians at the current levels by diagonality. Subtract those pairs with coefficients frozen at that state. For the resulting zero Hessian, differentiation of the symmetrizer identity gives $D^3P(h,\cdot,A\cdot)$ symmetric in its last two slots, since terms multiplying $D A$ vanish. Thus $D^3P$ has only pure entries. These are spanned by the two cubic tensors on the levels. The four tests therefore span all possible second and third jets **at the point**. By linearity (1) vanishes for every $C^3$ entropy. In the first assertion the quadratic tests alone suffice.

## 5. From conservation to uniqueness

We include the argument from PC-2732 for both families. Differentiating the conserved linear pair in $s$ gives conservation of $(R_s,S_s)$. Differentiating (6) for that linear pair, whose production is now zero, gives conservation of $\chi_s(R_s,S_s)$ for almost every $s$, again with no boundary term on the left. On the lifted strip define the $C^1$ potential
$$
 (Y_s)_x=R_s(u),\qquad (Y_s)_t=-S_s(u),\qquad Y_s(0,0)=0 .
$$
Existence follows by rectangle integration, first for convolutions and then by continuity. It is uniformly increasing and bi-Lipschitz in space and continuous in the parameter. Testing the indicator law with functions of $(t,Y_s)$ and changing spatial variable makes the indicator time independent almost everywhere in these coordinates. The same holds for its complement. $C^1$ tests are legitimate by smoothing.

It follows that the curve of constant $Y_d$ through a point with $w=d$ keeps this value throughout the strip. Indeed for a good level $s<d$ the initial strict inequality on a spacetime neighbourhood forces $w\ge s$ throughout the transported spatial interior by time independence and continuity. For good $s>d$ use the complement. Approach $d$ from both sides using continuity of the inverse potentials. This works from any slice, including endpoints by one-sided continuity. These level paths have velocity $\lambda$, and cannot meet if they start apart. Different levels forbid a meeting, and equal levels are ordered by the same strictly increasing potential.

For two ordered such paths of levels $d,e$ the derivative of their separation in the left path's coordinate $Y_d$ is $(\lambda R_d-S_d)(u)$ at the right path. This quantity vanishes on $w=d$ and its $w$ derivative at fixed $z$ is $\lambda_w R_d$ by entropy compatibility. Thus it has fixed sign and magnitude at least $c|e-d|$. The distance stays positive on $[0,T]$. If it is increasing, integrate back to zero to bound $|e-d|$ by $C$ times the spatial distance divided by $t$. If decreasing, integrate forward to obtain divisor $T-t$. The same holds for the second family. This gives interior Lipschitz bounds and at time zero one-sided Lipschitz bounds. Each initial invariant has finite variation by periodicity, and its variation measure is atomless by continuity.

Finally, for two solutions with the same initial profile, on a short slab $[0,\tau]$ let $D$ be the supremum of the absolute differences of corresponding normalized potentials over levels, families, space and time. The differences are periodic by conservation of each total mass and $D=O(\tau)$ by bounded time derivatives. For each invariant $w_i$ let $X_i^k(t,p)$ be the position in solution $k$ of the path from initial label $p$ at its own level. The label maps are continuous increasing homeomorphisms commuting with period translations, by nonmeeting and continuity in parameters. The positions for the same label differ by at most $CD$ from the inverse bound. If $m_i$ is the common initial invariant's variation measure on the lift, then
$$
 |w_i^1(t,x)-w_i^2(t,x)|
 \le \int {\bf1}_{|X_i^2(t,p)-x|\le CD}\,dm_i(p).
$$
All labels between the two inverse labels have their second positions in this interval by order. Along a line $x=x_0+Vt$ with speed larger by one than every absolute characteristic speed, each label contributes for time at most $2CD$. The contributing labels are within $C'(\tau+D)$ of $x_0$. Integrate the potential differences along these lines, bounding their derivative by a uniform constant times the sum of the invariant differences. Every terminal point is reached by such a line. Tonelli gives
$$
 D\le C''D\sum_i\sup_{x_0}m_i([x_0-C'(\tau+D),x_0+C'(\tau+D)]) .
$$
The coefficient tends to zero by periodicity and atomlessness. Thus $D=0$ on a positive interval and the solutions coincide there. Restart at any last common time less than $T$. This proves the two claims. $\square$
