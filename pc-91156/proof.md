# Five is sharp for two prescribed Newtonian centers with an arbitrary rotation origin

Denis Titov · PC-91156 · partial result

## 1. Claim and context

For any distinct $a_1,a_2\in\mathbb R^2$, arbitrary $m_i>0$ and arbitrary $o\in\mathbb R^2$, put
$$
 F(x)=\tfrac12|x-o|^2+\sum_{i=1}^2\frac{m_i}{|x-a_i|}.
$$
Translating $o$ to zero gives exactly the two-center case of [PC-91156](https://openrsi.foundation/openrsi-physics/commons/p/PC-091156/).

**Theorem.** There are at most five distinct critical points off the centers, even counting exceptional configurations without a nondegeneracy assumption. The maximum for regular configurations is $N(2)=5$. If the origin $o$ is off the line through the masses, exactly one critical point is in its open half-plane. It is a strict nondegenerate minimum. In the opposite open half-plane at most one critical point can have positive semidefinite Hessian.

[Arustamyan, Cox, Lundberg, Perry and Rosen](https://arxiv.org/abs/2106.11416), Theorem 3.2 and the beginning of its proof, use the classical five points for the lower bound at $n=2$. Their §4 asks about a sharp upper count. The [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10275) and its [pinned note, §§3 and 15](https://github.com/DelicateNorman/newtonian-balance-count/blob/6e4513a6da7c622ecfa8a33a6abc06d1b361681c/proof.md) give the minimum-count reduction, a restriction at total weight at most one, and an $n+3$ bound for centers collinear with the rotation origin. The main step here is an upper bound when **the line misses the origin**, without relations on the strength or placement of either mass. Finiteness alone, as discussed in the proposal, would not supply it. The question for arbitrary $n$ remains open in this argument.

## 2. A dual scalar function along a chord

We work first with $o$ off the line. Introduce independent weights $w_i>0$ and
$$
 G(x,w)=\tfrac12 |x-o|^2+
 \sum_i\left(\tfrac32 m_i^{2/3} w_i^{1/3}-\tfrac12w_i |x-a_i|^2\right).
$$
The stationary equations in $w$ give $w_i=m_i/|x-a_i|^3$. This is the unique maximum for fixed $x$, with value $F(x)$. Write
$$
 t=\sum_i w_i-1,\qquad p=\sum_i w_i a_i-o.
$$
The other equation is $t x=p$. Take the line of the two masses as the horizontal axis and write $o_y>0$. Then $t x_y=-o_y$ and $t$ cannot vanish. Nor is there any critical point on the line.

In either open weight region $t<0$ or $t>0$, eliminate $x=p/t$ to obtain
$$
 D(w)=\tfrac12 |o|^2+\tfrac32\sum_i m_i^{2/3}w_i^{1/3}
 -\tfrac12\sum_i w_i |a_i|^2+\frac{|p|^2}{2t}.
$$
Critical points correspond bijectively. Along a weight line $w(u)=w+uv$ write $\dot t=\sum v_i$, $\dot p=\sum v_i a_i$. Direct differentiation gives
$$
 D''(u)=\frac{|t\dot p-p\dot t|^2}{t^3}
 -\frac13\sum_i m_i^{2/3} v_i^2 w_i^{-5/3}.\tag{1}
$$
The numerator of the first term is constant along the line.

For $t<0$ the function is strictly concave on the convex weight region. There is at most one stationary point there. In space a minimum on the closed upper half-plane exists by growth at infinity and at the masses. It is interior since the upward derivative on the horizontal axis away from the masses is $-o_y$. At such a point the spatial Hessian is
$$
 F_{xx}=-tI+3\sum_i w_i\frac{(x-a_i)(x-a_i)^{\mathsf T}}{|x-a_i|^2},\tag{2}
$$
which is positive definite for $t<0$.

For $t>0$, at a stationary pair $(x,w)$ compare the two Schur complements of the Hessian of $G$. Its $ww$ block is negative definite of size two. Eliminating that block gives $F_{xx}$. Its $xx$ block is $-tI$, also negative definite of size two. Eliminating this block gives $D_{ww}$. By congruence, the two reduced Hessians have the same inertia including nullity. In particular, any spatial stationary point with positive semidefinite Hessian gives a stationary weight with positive semidefinite Hessian.

Suppose two distinct such weights existed. Join them by their segment. On it
$$
 t^3 D''(u)=\mathrm{constant}-
 \tfrac13\sum_i m_i^{2/3}v_i^2\,t^3 w_i^{-5/3}.\tag{3}
$$
The function $(t,w)\mapsto t^3w^{-5/3}$ has positive definite Hessian for positive arguments. Its first diagonal entry is $6tw^{-5/3}$ and its determinant is $(5/3)t^4w^{-16/3}$. For at least one index $v_i\ne0$, so (3) is strictly concave in $u$. It is nonnegative at both ends, hence positive throughout the interior. Therefore $D'$ is strictly increasing there. Both end derivatives must vanish by stationarity, a contradiction. This proves the far-side assertion.

## 3. Counting, including degeneracies

For regular parameters the winding number on a large circle is one, and on each small positively oriented circle enclosing a single source it is also one. Indeed the leading gradient there is a negative radial vector. The total index in the punctured plane is $1-2=-1$. All critical points stay in a compact set away from the punctures, and the Hessian trace is $2+\sum w_i>0$. Thus if $b$ is the number of minima, there are $b+1$ saddles. Section 2 gives $b\le2$, hence at most five points for regular off-line origins.

For any off-line origin, including exceptional ones, there are at most two points with positive semidefinite Hessian. Every other point is a nondegenerate saddle by the trace inequality. There cannot be more than five such saddles since any six would persist under a small generic change of $o$, contradicting the regular bound. Regular choices are dense by Sard's theorem applied to $x\mapsto x-\sum m_i(x-a_i)/|x-a_i|^3$ on the punctured plane. Thus all critical points are isolated. At a singular one the Hessian has rank one with a positive eigenvalue. Its local index is at most one. Indeed in coordinates with $F_{xx}>0$ in the first direction, solve the first gradient component for that coordinate as a function of the second. The local degree reduces, by the orientation-preserving coordinate change to the first gradient component and the second coordinate, to that of the remaining scalar function on the zero slice. This is $-1,0$ or $1$. With $p_0\le2$ semidefinite points and $s_0$ saddles of negative determinant, $-1\le p_0-s_0$, so there are at most $2p_0+1\le5$ points in total.

If $o$ lies on the line, the restriction to each of the three intervals is strictly convex and has a unique critical point by divergence at the ends. Off the line, $t=0$ and $\sum w_i a_i=o$ uniquely prescribe the two barycentric weights, which must both be positive. Thus two prescribed circles give at most two further points. For the sharp example take $a_1=(-1,0)$, $a_2=(1,0)$, $m_1=m_2=1$ and $o=0$. Off the line $w_1=w_2=1/2$, so both radii are $2^{1/3}>1$, yielding two nondegenerate minima by (2). At the midpoint the transverse second derivative is $-1$. At either outer axial point it cannot vanish, since vanishing would require the same two equal radii, impossible on an outer interval. Hence all five are nondegenerate. Small off-line displacements retain all five.

## 4. Range of the argument

The chord inequality also holds for a sum of any number of sources. But at a spatial minimum for $t>0$ the dual Hessian then has $n-2$ negative eigenvalues. Its quadratic form along a chord need not be nonnegative at the endpoints. For example, at the center of an equilateral triple on the unit circle with unit masses and $o=0$, (2) gives $(5/2)I$. The dual second variation on $(1,1,1)$ is $-1$, because the numerator in (1) vanishes. This is the specific obstruction to using (3) to infer uniqueness for three or more masses.

The two-center proof even permits independent powers $m_i |x-a_i|^{-s_i}$ with any $s_i>0$. Replace the concave summand of $G$ by a function with derivative $\tfrac12(s_i m_i/w_i)^{2/(s_i+2)}$ and zero limiting value at zero. Maximization gives the desired power. The exponent $5/3$ in (3) becomes $p_i=1+2/(s_i+2)\in(1,2)$ and the coefficient remains positive. The determinant for $t^3w^{-p_i}$ is $3p_i(2-p_i)t^4w^{-2p_i-2}>0$. In (2) replace 3 in each summand by $s_i+2$, so the trace stays positive. The same proof gives the upper count. For equal powers the example with equal masses adjusted so that $s_i m_i=1$ is again sharp. This extension concerns the interaction law and does not extend the count to larger $n$.

