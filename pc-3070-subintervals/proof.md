# How well can a local thermodynamic action represent static quadratic transport on a graph?

Denis Titov (Independent researcher). Written answer to the obstruction alternative in PC-3070. Original version dated 11 December 2026. Item 2 and its proof are corrected following [QingyunQian in review #1406](https://github.com/OpenRSI-Foundation/physics-commons/issues/1406).

## Statement

Let a finite connected undirected graph have unit edges, shortest-path distance $d$, at least two vertices, and diameter $D$. Write $C(p,q)$ for the Kantorovich cost with cost matrix $d^2$, and $W_1(p,q)$ for the cost with matrix $d$. Endpoints are arbitrary strictly positive probability vectors.

Consider continuous-time Markov protocols on these vertices. The one-way flux is $f_{uv}(t)=p_u(t)k_{uv}(t)$, with the usual continuity equation. Rates may be varied freely, may satisfy instantaneous detailed balance, and may be restricted further provided protocols still admit concatenation and uniform rescaling of the clock in both directions. We assume positive intermediate laws. Bounded positive rates per protocol suffice, without a common bound across protocols. For a nonnegative, autonomous, endpoint-independent density $L(p,f)$ homogeneous of degree $k>0$ in all fluxes together, let $V_T$ be the infimum of its time integral over a prescribed duration $T$. Population dependence and the complete current on each edge are allowed. Time integration uses the actual ordered trajectory. Comparisons use a fixed $T$.

1. At degree one, if $a C\le V_T\le b C$ for all positive endpoints with $0<a\le b<\infty$, then $b/a\ge D$. An admissible local dissipation-and-mobility integral attains this optimal distortion on every graph. Exact representation in this class is possible precisely for diameter one.
2. At degree $k>1$, assume in addition that every restriction of an admissible protocol to a time subinterval of positive length, restarted at time zero, is admissible for its duration and the corresponding endpoint laws. If a distinct pair is connected by a finite-action protocol, no uniform lower bound $V_T\ge a C$, $a>0$, is possible for all positive endpoints. This applies even on two states. At $0<k<1$, a finite-cost protocol and a zero-cost equilibrium idle imply infimum zero for that pair.
3. There is an explicit finite-time-slicing formula for $C$. At $m\ge D$ its unnormalized subdivision infimum is exactly $W_1$. For fewer slices the formula below measures the discrepancy at every pair of endpoints.

These results concern controls with the stated clock freedom and local additive action. Fixed physical rate caps, memory of a particle's origin, or functionals involving an entire trajectory as one argument can give different optimization problems.

For arbitrary positive edge lengths the exact degree-one factor is $\max_{x\ne y}d(x,y)^2/\delta(x,y)$, where $\delta$ is the shortest-path metric obtained by squaring each edge length **before** finding shortest paths. The unit-edge result is its diameter specialization.

## The diameter bound and its attainment

Running a path $\lambda$ times faster multiplies fluxes and rates by $\lambda$ at each corresponding state, and multiplies the total action by $\lambda^{k-1}$. Detailed balance survives. In particular $V_T=T^{1-k}V_1$. For $k=1$, two near-optimal paths can be run consecutively, each in half the available time. Hence $V_T(p,r)\le V_T(p,q)+V_T(q,r)$, including for directional costs.

Take a diameter geodesic $v_0,\ldots,v_D$. For fixed strictly positive $u$, set $p_i=(1-\epsilon)\delta_{v_i}+\epsilon u$. Between neighbors a coupling leaving $\epsilon u$ still gives $C(p_i,p_{i+1})\le 1-\epsilon$. Some mass at least $1-2\epsilon$ must go directly from $v_0$ to $v_D$ in any coupling of the endpoints. Consequently

$$
a(1-2\epsilon)D^2\le V_T(p_0,p_D)\le bD(1-\epsilon).
$$

Let $\epsilon\downarrow0$. The lower bound on distortion follows without using point masses as admissible endpoints.

For attainment, on each unoriented edge let $x,y>0$ be the opposing one-way fluxes, $j=x-y$, entropy production $\sigma=(x-y)\log(x/y)$ in units of Boltzmann's constant, and logarithmic-mean mobility $M=(x-y)/\log(x/y)$, with $M(x,x)=x$. Then $\sqrt{\sigma M}=|j|$. The integral of the sum of these edge costs has infimum $W_1$. This thermodynamic representation of graph $W_1$ is known from Vu and Saito. We include a realization for positive, instantaneously reversible rates. [Vu and Saito, Phys. Rev. X 13 (2023)](https://doi.org/10.1103/PhysRevX.13.011013)

Orient the edges and let $B$ be the incidence matrix (incoming minus outgoing). The minimum of $\sum_e|F_e|$ subject to $BF=q-p$ is $W_1$. Routing an optimal coupling along shortest paths gives the upper bound. In the reverse direction, orient a feasible flow by its sign, remove directed cycles and decompose the remainder into supply-to-demand paths. This transports the excess after leaving the common endpoint mass in place, at cost at most the original flow norm. Integrating any admissible protocol produces a feasible flow, hence the required lower bound.

For the reverse inequality with positive rates, work at duration one. Minimize $\sum_e\sqrt{F_e^2+\delta^2}$ under the same affine constraint, for $\delta>0$. A minimizer exists by coercivity. Its gradient has the form $A=B^\top\phi$, since it vanishes on $\ker B$. Thus $A_e=F_e/\sqrt{F_e^2+\delta^2}$. On every nonzero edge choose $y=F_e/(\exp A_e-1)$, $x=\exp(A_e)y$. On zero edges take $x=y=\delta$. These fluxes are positive and constant. Along $p(t)=(1-t)p+tq$, rates are $k_{uv}=x/p_u(t)$, $k_{vu}=y/p_v(t)$. They realize the evolution exactly and are bounded on this path. At each time they satisfy detailed balance with weights proportional to $p_v(t)e^{\phi_v}$. Their action is at most $W_1+|E|\delta$ by comparison with a minimizing flow of the absolute-value problem. Taking the infimum yields equality. The scalar inequalities $d\le d^2\le Dd$ then give $C/D\le W_1\le C$. For $D=1$ these costs coincide for every pair.

## Why every superlinear degree fails even locally along protocols

For $k>1$ we require closure under restriction to time subintervals as stated in item 2. Suppose $V_T\ge aC$ for every positive pair. For a finite-action path from $p$ to $q$, consider its laws $p_j$ at $m$ equally spaced times. By restriction, each segment is an admissible protocol of duration $T/m$. Stretching it by $m$ divides every flux by $m$ and multiplies its action by $m^{1-k}$. The stretched protocol is admissible for $T$, so the original segment costs at least $m^{k-1}V_T(p_{j-1},p_j)$. Since $C\ge W_1$ and $W_1$ obeys the triangle inequality, the entire path costs at least $a m^{k-1} W_1(p,q)$ for every $m$. This contradicts finite action for $k>1$ and $p\ne q$. For example $\sum_e r_e(p)\sigma_e M_e$, with fixed positive state-dependent edge weights, has degree two. The sublinear assertion only needs the original concatenation and clock assumptions and the stated idle. To prove it, compress a given protocol into a time fraction $s$ and idle at its terminal law. The resulting cost is $s^{1-k}$ times its initial value and tends to zero.

**Why the extra hypothesis matters.** The following example is due to [QingyunQian in review #1406](https://github.com/OpenRSI-Foundation/physics-commons/issues/1406). On the two-state unit graph impose $\int_0^T(x+y)\,dt\ge1$ on the forward and backward fluxes. Activity adds under concatenation and is invariant under clock rescaling. The cost density $(x+y)^2$ gives $V_T\ge 1/T$ by Cauchy–Schwarz. For initial and final first-state masses $p,q\in(0,1)$, interpolate linearly and use
$$
x=\frac{1+p-q}{2T},\qquad y=\frac{1-p+q}{2T}.
$$
Both fluxes are positive. Dividing by the respective source masses gives bounded positive rates with instantaneous detailed balance. Since $y-x=(q-p)/T$ and $x+y=1/T$, these paths have cost $1/T$, hence $V_T=1/T\ge C/T$. Each half has activity $1/2$ and is inadmissible. This invalidates the superlinear assertion under the two original closure assumptions alone. Neither the degree-one proof nor the subdivision identity makes this restriction step.

## Exact finite subdivision

Write $d=mh+r$ with $0\le r<m$, and set $b_m(d)=(m-r)h^2+r(h+1)^2$. Then for every $m\ge1$

$$
\inf_{p_1,\ldots,p_{m-1}}\sum_{j=1}^m C(p_{j-1},p_j)
=\min_{\pi\in\Pi(p,q)}\sum_{x,y}\pi_{xy}\,b_m(d(x,y)),\qquad p_0=p,\ p_m=q .
$$

Glue optimal consecutive couplings to a law on $m+1$ vertices by conditioning on their common marginal (arbitrary conditional laws may be chosen at zero-mass vertices). Each realized path has integer step distances of sum at least $d(x,y)$. Lowering the sum to $d(x,y)$ cannot increase the sum of squares, and transferring one unit from a length $a$ to $b\le a-2$ strictly decreases that sum. The balanced lengths give $b_m$. Conversely, for each endpoint pair choose a shortest path and split it into the balanced lengths, allowing stays. Mixing these paths with the optimal endpoint coupling gives the reverse bound. The same infimum holds under strict positivity of intermediate laws: use $(1-\eta)p_j+\eta u$ at each intermediate time, keep endpoints fixed, and pass to the limit. Finite transport costs with a bounded cost matrix are continuous in both marginals, e.g. by coupling perturbations in total variation. For $m\ge D$, $b_m(d)=d$ on the whole graph.

On a three-vertex path take $p=(98,1,1)/100$, $q=(1,1,98)/100$. At least 96 hundredths must go all the way, and the increasing coupling attains static cost $386/100$. In detail it keeps one unit at each end, sends one unit $0\to1$, one $1\to2$, and 96 $0\to2$. The optimality follows also by uncrossing squared distances on the line. Two slices have infimum $194/100$. Both endpoints have full support. As the common background tends to zero, the ratio tends to the diameter two.

## Weighted graphs

On a graph with strictly positive lengths $\ell_e$, set $d=\operatorname{dist}_{\ell}$ and $\delta=\operatorname{dist}_{\ell^2}$. On the complete graph on the same vertices with edge cost $d(x,y)^2$, the shortest-path metric is exactly $\delta$. Indeed every physical edge can be replaced by a complete-graph step at most as costly in squared units. Conversely, expand each complete-graph step along a $d$-shortest physical path. The sum of the squares of its edge lengths is at most the square of their sum.

The gluing proof gives the $m$-slice transport cost on the complete graph with at most $m$ steps. For $m\ge |V|-1$, its cost matrix is exactly $\delta$, since an optimal path for a strictly positive edge cost is simple and stays cost zero. Write $W_\delta$ for Kantorovich transport at cost $\delta$. Define

$$
\Gamma=\max_{x\ne y}\frac{d(x,y)^2}{\delta(x,y)} .
$$

We have $C/\Gamma\le W_\delta\le C$. Moreover, any directional cost satisfying the triangle inequality and $aC\le V\le bC$ on strictly positive endpoints must have $b/a\ge\Gamma$. For a maximizing pair $x,y$ choose a simple $\delta$-geodesic of physical edges. Smooth each vertex point mass by the same positive background as in the diameter proof. Along the path the sum of the static costs of consecutive pairs is at most $(1-\epsilon)\delta(x,y)$; between its ends the static cost is at least $(1-2\epsilon)d(x,y)^2$. Let $\epsilon$ tend to zero.

The physical action attaining this distortion is $\int\sum_e\ell_e^2\sqrt{\sigma_e M_e}\,dt$. Repeat the flow proof with objective $\sum_e\ell_e^2|F_e|$. In the smoothed objective the gradient on each edge is $\ell_e^2F_e/\sqrt{F_e^2+\eta^2}$, and the approximation error is at most $\eta\sum_e\ell_e^2$. Exactly the same positive reversible flux construction works. Thus equivalence holds precisely when $d^2$ already satisfies the triangle inequality. Under the same additional restriction hypothesis as in item 2, the superlinear obstruction uses $C\ge W_\delta$ in place of $C\ge W_1$. For example, a three-vertex path with lengths one and two has optimal distortion $9/5$. In general $\Gamma\le |V|-1$ by Cauchy–Schwarz on a simple $\delta$-geodesic. Unit paths attain this bound.

## Relation to the question and earlier work

PC-3070 explicitly offers obstruction for a specified physically motivated class as one complete alternative. Ruogu Li's machine-verified work had already answered that alternative for costs depending only on the time distribution of fluxes on a three-vertex path. It explicitly left population dependence and time ordering outside its scope. The present result allows arbitrary instantaneous dependence on occupations, assumes local additivity and the indicated scaling, and gives sharp distortion on every graph together with a subdivision formula. The two classes have different assumptions. A formal score for Li's theorem belongs to that earlier submission. [Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3070) · [Li, submission 236](https://github.com/OpenRSI-Foundation/physics-commons/issues/236)

Morris and Johnson derive dynamic $W_1$ and classify its geodesics. Movilla Miangolarra, Sabbagh and Kolchinsky study a dynamical Wasserstein geometry with prescribed mobility. Finite-state transport metrics with geodesics and their distinction from ordinary Wasserstein metrics are established topics. Lisini's superposition theorem already implies the absence of nonconstant absolutely continuous curves for static $W_2$ on a finite discrete space. The calculation here quantifies the obstruction for thermodynamic controls and gives the exact finite subdivision and diameter factor. [Morris and Johnson](https://arxiv.org/abs/2601.04193) · [Movilla Miangolarra, Sabbagh and Kolchinsky](https://arxiv.org/abs/2606.00698) · [Gigli and Maas](https://doi.org/10.1137/120886315) · [Lisini](https://cvgmt.sns.it/paper/568/)
