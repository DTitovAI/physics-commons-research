# No two continuous all-entropy solutions for the polynomial flux

**Denis Titov · Independent researcher · PC-2732**

## Claim and scope

For $f(a,b)=((1+a/2)b,a-b^2/2)$ there is $\epsilon_0>0$ such that in **any** open ball contained in $B_{\epsilon_0}(0)\cap\{b\ne0\}$ there is at most one continuous periodic solution on a closed time slab with prescribed initial profile satisfying all the convex entropy inequalities of [PC-2732](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2732). Consequently the existence assertion for arbitrarily small balls is false. Our argument needs just smooth convex pairs on the ball. The question allowing all differentiable convex pairs includes these.

The proof also works locally for general two-field systems with both fields genuinely nonlinear, including those with straight characteristic curves. The two speeds may be close to degeneracy as one changes balls. No uniform genuine-nonlinearity constant across balls is needed.

Indeed put $s=\sqrt{1+a/2+9b^2/16}$. Direct differentiation gives
$$
 \lambda_\pm=-b/4\pm s,\quad r_\pm=(\lambda_\pm+b,1),\quad
 D\lambda_\pm\,r_\pm=\pm3b/(4s),\quad
 Dr_\pm\,r_\pm=(1\pm3b/(4s),0).
$$
Thus both curvatures are nonzero even at the origin, and the genuine-nonlinearity derivatives are nonzero off $b=0$. No use of the curvature sign is needed. The [entropy conservation lemma](rigidity.md) and its entropy families can be fixed in a single neighbourhood of zero. Choose $\epsilon_0$ accordingly. Write $(w,z)$ for its Riemann coordinates. The two given solutions have compact range in their common ball. All arguments below use just these two ranges, so the distance to the line $b=0$ is positive.

## 1. Exact transport of each level

We use the notation of the lemma. For each level $d$ consider its entropy pair $(R_d,S_d)$ with strictly positive density, and velocity $b_d=S_d/R_d$. The potential $Y_d$ on the lifted strip satisfies
$$
 (Y_d)_x=R_d(u),\qquad (Y_d)_t=-S_d(u).
$$
This $C^1$ potential exists since the continuous fields have zero divergence. For example integrate around rectangles using convolution and then take coordinate increments. Normalize $Y_d(0,0)=0$. All potentials extend to the initial and final slices by continuity. They are increasing bi-Lipschitz maps of space onto the line at fixed time, with uniform bounds. Consequently curves of constant $Y_d$ are the unique integral curves of $b_d$.

The pair $\mathbf1_{\{w>d\}}(R_d,S_d)$ is also conserved for almost every $d$. One proof is to average over levels against a smooth test density. The resulting pair is smooth and compatible, as differentiation of the moving upper limit introduces $S_w(u)=\lambda(u)R_w(u)$, where the subscript denotes evaluation at the current level. Apply conservation, Fubini and a countable dense family of tests. The same holds with $w<d$. The coordinate $y=Y_d(t,x)$ therefore makes each indicator time independent, as seen by testing with $\varphi(t,Y_d)$ and using the Jacobian $R_d$. Such $C^1$ tests are justified by smooth approximation.

In fact if $w(0,x_0)=d$, then
$$
 w(t,Y_d(t,\cdot)^{-1}Y_d(0,x_0))=d . \tag{1}
$$
For any good level $e<d$ the initial strict inequality at $x_0$ holds on a neighbourhood. Time independence in the mass coordinate and continuity imply the weak inequality $\ge e$ at every point of its transported interior, including every time. Use $e>d$ in the same way. Let the good levels tend to $d$ from both sides, using continuity in the parameter and the uniform inverse bound. This proves (1), also with any slice as starting slice, forward or backward. No differentiation of $w$ was required. The level curves in (1) travel with speed $\lambda(u)$.

## 2. Spacing and bounded variation at the initial time

Two curves of the family in (1) issuing from distinct points at any slice cannot meet. Different levels forbid meeting by continuity, and equal levels by strict ordering in the same potential. Let their values be $d,e$ and let the left curve be $x_1$, the right $x_2$. Differentiate their distance in the left level coordinate,
$$
 \frac{d}{dt}\left[Y_d(t,x_2)-Y_d(t,x_1)\right]
     =(\lambda R_d-S_d)(u(t,x_2)). \tag{2}
$$
At fixed $z$, $(\lambda R_d-S_d)_w=\lambda_w R_d$ with $w$ denoting a state derivative here. The difference vanishes on $w=d$. On the compact ranges, $|\lambda_w|$ is bounded below and its sign is fixed. For sufficiently close levels the segment from $(e,z(t,x_2))$ to $(d,z(t,x_2))$ stays in this nondegenerate neighbourhood uniformly. Hence the derivative in (2) has the sign of $\lambda_w(e-d)$ and magnitude at least $c|e-d|$. This use of short segments is important when the ball lies close to the line $b=0$.

At a slice $t$, if $\lambda_w(e-d)<0$, positivity of the distance up to time $T$ implies $|e-d|\le C(x_2-x_1)(t)/(T-t)$. For the opposite sign, use time zero to obtain the bound with denominator $t$. Uniform continuity guarantees close levels at sufficiently close points. Subdivision extends the resulting one-sided bounds to any pair of lifted points in order. In particular the invariants are Lipschitz on compact interior strips. At time zero one of the two bounds still holds. Periodicity makes the total upward and downward variations on any cyclic partition equal, so each initial invariant has finite variation. Its variation measure is atomless by continuity. This conclusion was derived from existence on a positive interval. Initial regularity beyond continuity was not assumed.

## 3. Uniqueness up to the rough initial slice

Here is a direct way to avoid a nonintegrable Lipschitz constant at time zero. Write $Y^k_{i,d}$ for both families $i=1,2$ and both solutions $k=1,2$, using the same normalizations. The difference for each pair is periodic, by conservation and common initial data. On a short slab $[0,\tau]$ let
$$
 D=\max_{i,d}\ \sup_{t,x}|Y^1_{i,d}(t,x)-Y^2_{i,d}(t,x)|.
$$
It is finite and $O(\tau)$ by the time derivative bound. For family $i$, the map from the initial label $p$ to the position $X^k_i(t,p)$ given by (1) with the initial level at $p$ is continuous, increasing, onto and commutes with periodic translations. It is a homeomorphism by the no-meeting argument. At a given $(t,x)$ use the inverse label of the first solution. Its corresponding position in the second solution differs by at most $C D$, by the inverse bound for $Y^2$. Thus, with $m_i$ the periodic initial variation measure,
$$
 |w_i^1(t,x)-w_i^2(t,x)|\le
 \int \mathbf1_{\{|X_i^2(t,p)-x|\le C D\}}\,dm_i(p).
$$
Indeed the initial labels between the two inverse labels all have their second position within this interval.

Along a straight line $x=x_0+Vt$ with $V$ exceeding all characteristic speeds in absolute value by at least one, each fixed label contributes during a set of length at most $2CD$. Contributing labels are within $C'(\tau+D)$ of $x_0$. Integrating the potential differences along such lines, their derivatives are bounded by $C\sum_i|w_i^1-w_i^2|$ since the entropy pairs are uniformly smooth. Every terminal point can be reached by such a line. Tonelli's theorem now gives
$$
 D\le C'' D\sum_i\sup_{x_0}m_i([x_0-C'(\tau+D),x_0+C'(\tau+D)]).
$$
The coefficient tends to zero by atomlessness and periodicity. Therefore $D=0$ and the two solutions agree up to a positive time. Restart at any last common time less than $T$, using the same argument or the interior Lipschitz bound. Continuity gives equality on the closed slab. $\square$

This proof concerns simultaneous entropy admissibility. The question about a *single* entropy for the particular oscillatory construction is treated [separately](waves.md).
