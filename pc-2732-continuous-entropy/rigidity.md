# Continuous entropy solutions on a small state ball conserve every entropy

**Denis Titov · Independent researcher · PC-2732**

## 1. The local theorem

Consider $u_t+f(u)_x=0$ for two conserved variables in one space dimension. Let $f$ be smooth and strictly hyperbolic near $p$. Then on a sufficiently small ball about $p$, every continuous weak solution dissipating every smooth convex entropy **conserves every smooth entropy pair constructed below**, and every entropy pair smooth on a neighbourhood of that ball. This is an interior assertion. It does not assume curvature, genuine nonlinearity, variation bounds, a modulus of continuity, a particular approximation or uniqueness of ordinary differential equations with continuous velocity.

More precisely, one may fix the ball once for the entropy tests and consider any smaller ball with the entropy hypotheses on that smaller ball only. We use small open rectangles in Riemann coordinates with closures inside the chart. Restrictions of the constructed pairs to the actual state ball are admissible. All tests in space and time below are local. One may work with the periodic lift on the line.

Write $\mathcal D(P,Q)=\partial_t P(u)+\partial_x Q(u)$, with a nonpositive sign for convex entropy production. For any fixed uniformly convex smooth entropy $P_*$ put $\mu=-\mathcal D(P_*,Q_*)$. It is a positive locally finite measure. Every smooth entropy with bounded Hessian has production dominated in absolute value by $C\mu$, by applying the hypothesis to $C P_*\pm P$. Only the uniform Hessian lower bound of $P_*$ and an upper norm bound for the Hessian of $P$ are used. A choice of $P_*$ is supplied in Section 2.

The main issue is to justify truncation at an invariant level. A direct chain rule on the continuous solution would be unwarranted. The key is a one-dimensional signed transport identity applied both forward and backward to integrals over moving intervals.

## 2. The entropy families

Take smooth local Riemann coordinates $(w,z)$, writing the state as $U(w,z)$. They are found by straightening each of the two nonvanishing eigenvector fields separately and taking the invariant of the other field as a coordinate. Strict hyperbolicity gives independent differentials. Centre the coordinates at $p$. Write $\lambda,\sigma$ for the speeds in the $U_w,U_z$ directions. 

For a smooth density $P(w,z)$ the flux equations and their compatibility condition are

$$
 Q_w=\lambda P_w,\quad Q_z=\sigma P_z,\qquad
 P_{wz}=A P_w+B P_z,\qquad
 A=-\lambda_z/(\lambda-\sigma),\quad B=\sigma_w/(\lambda-\sigma).
 \tag{1}
$$

For each level $a$ define $E_a$ by the data $E_a(a,z)=0$, $E_a(w,0)=w-a$. Its flux $F_a$ is normalized to vanish on $w=a$. Define $H_a,J_a$ the same way using data $(w-a)^2/2$ on $z=0$. The solutions are smooth jointly with the level. Indeed for data $g(w)$ on $z=0$ and zero on the other line, $g(a)=0$, the first derivatives $P_w,P_z$ are the fixed point of

$$
 p_1=g'(w)+\int_0^z (A p_1+B p_2)(w,s)\,ds,\qquad
 p_2=\int_a^w (A p_1+B p_2)(r,z)\,dr.
$$

This is a contraction in the sup norm on small rectangles. The two mixed derivatives agree. Smoothness follows by differentiating the Volterra equations. For example $\partial_w p_2$ and $\partial_z p_1$ are already given by the integrand, and $\partial_w p_1,\partial_z p_2$ solve scalar linear integral equations. Translating $w$ by $a$ fixes the integration limits in the translated variables, so parameter derivatives solve the same contraction with smooth lower order terms. Iteration gives all orders, on a smaller common rectangle if necessary. The compatible flux follows by integration.

Every entropy Hessian in the conserved variables has zero mixed entry on the two eigenvectors, since $D^2_u P\,Df$ is symmetric. The derivative $E_{a,w}$ is positive near the centre by the data, so $E_a$ has the sign of $w-a$. The pair $(R_a,S_a)=(-\partial_a E_a,-\partial_a F_a)$ has strictly positive density on a small rectangle and $S_a=\lambda R_a$ on the level. Both $H_a,J_a$ and their first level derivatives vanish there. On the level the Hessian of $H_a$ is
$$
 D^2_u H_a= c_a(z)\,D_u w\otimes D_u w,\qquad c_a(z)>0 ,
 \tag{2}
$$
by the double zero and the value $c_a(0)=1$. The identical construction with the two coordinates interchanged will be used as well.

In particular $P_*=H_0+\widetilde H_0$ using the two families has positive definite Hessian at the centre, hence is uniformly convex on a small ball. This justifies the domination in Section 1.

## 3. A signed transport lemma

Let $e,b$ be continuous on a strip, with $b$ bounded, and let $m=\partial_t e+\partial_x(be)$ be a signed locally finite measure. Suppose $|m|(\{e=0\})=0$. Then
$$
 \partial_t e_+ +\partial_x(be_+)=\mathbf1_{\{e>0\}} m .\tag{3}
$$
Only the one-dimensional space variable and continuity are used. In particular no uniqueness of the trajectories of $b$ is needed. The proof is local, or one can work on the whole spatial lift with compactly supported tests.

For any continuous pair $(P,Q)$ with signed measure divergence, the integral of $P$ over an interval with Lipschitz endpoints $l(t)\le r(t)$ changes by the enclosed divergence and the time integral of
$$
 (Q-\dot l P)(t,l)-(Q-\dot r P)(t,r).
$$
Indeed test with the difference of two smoothed Heaviside functions at the endpoints and a time cutoff. Continuity gives the indicated traces, even at times when the endpoints coincide. The divergence assigns no mass to a Lipschitz graph. Test its restriction by a smooth weight times a shrinking tent about the graph. Opposite normal derivatives cancel on the limiting continuous values, and the undifferentiated layer tends to zero in area. For fixed thickness one may smooth Lipschitz tests with uniformly bounded derivatives before passing to the limit. This proves zero restriction of the signed measure, hence of its variation, on each such graph. Horizontal time slices work the same way.

Take a nonnegative smooth compactly supported test $\varphi$ and put
$$
 I(t)=\int\varphi(t,x)e_+(t,x)\,dx,\qquad
 g=\varphi m+e(\varphi_t+b\varphi_x)\,dt\,dx .
$$
The latter is the divergence of $(\varphi e,b\varphi e)$ and gives no mass in variation to $\{e=0\}$. On a short step $[s,t]$ choose finitely many disjoint closed intervals inside the terminal open set $e(t,\cdot)>0$. Trace all endpoints backwards under $\dot x=b(t,x)$, possible by bounded continuity. Sort the paths at each time by order statistics. These sorted paths still solve the equation, since maxima and minima of two solutions solve it, including at contacts. At the terminal time they retain the prescribed order. Pair consecutive paths to sweep the intervals, writing $D$ for their union in the strip. The swept interiors are disjoint and touching boundaries have zero mass. The side contributions vanish. Consequently
$$
 \int_{\text{terminal intervals}}\varphi(t,x)e_+(t,x)\,dx
 =\int_{D_s}\varphi(s,x)e(s,x)\,dx+\int_D dg
 \le I(s)+\int_D dg. \tag{4}
$$
This uses the **signed** starting integral. No preservation of a strict sign along individual paths is assumed.

Partition the temporal support, starting and ending outside it, with mesh $\delta$. Fix $\xi>0$. Use a fixed compact spatial interval containing the support with room to spare. At each terminal time cover every point of $e\ge \xi$ on this interval, together with a spatial margin of $2(1+\|b\|_\infty)\delta$, by the terminal intervals. For small enough mesh this is possible by uniform continuity on the enlarged compact strip. Add finitely many intervals in the positive set so the remaining terminal integral is as small as desired, and merge overlaps. On the support of $g$ every point of $e\ge 2\xi$ in the step then lies in $D$, since at its own spatial coordinate the terminal value is at least $\xi$ and the two surrounding endpoints cannot travel through the margin. Conversely every point of $D$ there has $e\ge-\xi$ by the speed bound and uniform continuity. For the latter assertion a point between the paths at any time has spatial distance at most $\|b\|_\infty\delta$ from the associated terminal interval.

Sum (4) with the total missed terminal integral tending to zero. The $I$ terms telescope. We get
$$
 0\le\int_{\{e>0\}}dg+|g|(\{|e|\le2\xi\}).
$$
Let $\xi\downarrow0$. Reversing time and replacing $b$ by its negative yields the reverse inequality for the same test, since the signed divergence changes sign. Thus $\int_{\{e>0\}} dg=0$, which is (3). The argument works equally on compact subrectangles by keeping the paths a small step away from the outer boundary.

## 4. Exact restriction of vanishing pairs

For almost every $a$ the set $\{w=a\}$ has zero $\mu$ measure by a countable exhaustion. Take one such level and put $\chi=\mathbf1_{\{w>a\}}$. If $(P,Q)$ is a smooth entropy pair vanishing there in state space, apply (3) to
$$
 e=E_a+\theta P,\qquad b=\frac{F_a+\theta Q}{E_a+\theta P}
 \tag{5}
$$
evaluated on the solution. Here $\theta$ is zero or sufficiently small. The denominator has the sign of $w-a$ and a simple zero on the level since $E_{a,w}>0$. Division of both members by $w-a$ gives a smooth bounded velocity, with value $\lambda$ on the level. The signed divergence is dominated in variation by a multiple of $\mu$ and thus assigns no mass to this zero set. Subtract (3) at $\theta=0$ from the identity at nonzero $\theta$ and divide by $\theta$. This proves
$$
 \mathcal D(\chi P,\chi Q)=\chi\,\mathcal D(P,Q).
 \tag{6}
$$
Here the left side denotes the divergence of the displayed fields. In particular the signed transport lemma needs neither a convex level function nor any constraint on characteristic curvature.

## 5. Removing all production

Use (6) first for $(H_a,J_a)$ and then for $(\partial_a H_a,\partial_a J_a)$. These are eligible by their zeros on the level. For every fixed spacetime test, differentiating the left side of the first identity in $a$ gives the left side of the second in parameter distributions. This follows by integrating by parts in the level variable at each spacetime point, since the first pair vanishes at the moving endpoint.

Write $\mathcal D(H_a,J_a)=h_a\,\mu$. One can choose representatives locally $C^1$ in $a$ at $\mu$-almost every point, with derivative the density of $\mathcal D(\partial_a H_a,\partial_a J_a)$. Indeed the density map is bounded in $L^\infty(\mu)$ by a fixed multiple of the Hessian norm of the input. The same bound applied to first and second parameter derivatives gives simultaneous Lipschitz representatives for the family and its first derivative by starting on a countable dense set. The uniform Taylor remainder identifies the derivative. All assertions can be made on a common full measure set.

Now the derivative of the right side of (6) for $H_a$ is the right side for $\partial_a H_a$ **minus** the measure supported at $a=w(t,x)$ with coefficient $h_{w(t,x)}(t,x)\,d\mu(t,x)$. Testing with products of functions of $a$ and spacetime, or just a parameter cutoff equal to one on the range, proves
$$
 h_{w(t,x)}(t,x)=0\quad\mu\text{-a.e.}
$$
The same proof with the other family gives $\widetilde h_{z(t,x)}(t,x)=0$.

At the centre the sum $H_0+\widetilde H_0$ has positive definite Hessian by (2). Shrink the rectangle at the outset so $H_a+\widetilde H_b-\epsilon P_*$ is convex on the small convex state ball for every pair of levels in the required range and some fixed $\epsilon>0$. Thus $h_a+\widetilde h_b\le-\epsilon$ simultaneously for all levels at $\mu$-almost every point, by continuity in the parameters from rational levels. Substitution of the two actual invariant values is impossible unless $\mu=0$. Section 1 now gives conservation of all the smooth pairs in the statement.

**Dependence on assumptions.** The proof uses continuity both for moving boundaries and for the coverage in (4). It does not classify merely bounded solutions. The convex entropy family is essential to the argument. A single given entropy has not been used as a substitute for all the tests. $\square$
