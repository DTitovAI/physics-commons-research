# A hyperbolic triangle bound for the prescribed wall limit

**PC-1600. Partial result.** [Kei Irie, Sections 2.1 and 3, Proposition 3.1(ii) and Corollary 1.6](https://arxiv.org/abs/1403.1953) already supplies the qualitative negative answer and the periodic bound $6r$ in dimension two via the admissible wall approximation. We refine this bound. Write $r$ for the inradius of a table in the question, with curvature normalized to $-1$, and $g_0$ for the genus of the ambient surface. There is an admissible closed orbit of length at most
$$
 P(r)=6\,\operatorname{arsinh}\left(\tfrac{\sqrt3}2\sinh r\right)<6r,
 \qquad r\le \operatorname{arcosh}(2g_0-1).                         \tag{1}
$$
The construction works for each fixed smoothing of the wall in the specified scheme. No convexity or uniform collar width is needed across the sequence. It does not settle finiteness of the capacity of the entire closed base's disk cotangent bundle.

## 1. Scope and prior results

This addresses the embedded-table question of [J. Bimmermann, pp. 4–5](https://arxiv.org/abs/2602.12896) as specified in [PC-1600](https://openrsi.foundation/openrsi-physics/commons/p/PC-001600/). We use [Bimmermann and Sohn, §2, Definitions 6 and 8 and Remark 9](https://arxiv.org/abs/2608.20177). Approximate trajectories must converge in $H^1$ on the normalized period and have positive limiting period. In [A.-M. Vocke, §3.2.1, equations (3.8)–(3.10)](https://archiv.ub.uni-heidelberg.de/volltextserver/30311/1/Dissertation_Vocke_Bib.pdf) the penalty $U=h^{-2}$ is $d^{-2}$ near the boundary for boundary distance $d$, and constant off the collar. We take zero magnetic and background potentials. Additive constants in the penalty do not affect the orbits.

The qualitative obstruction can already be deduced by combining known results. Bimmermann and Sohn's Theorem 10 gives $s_g(\Omega)\le c_{HZ}(D^*\Omega)$. In the ambient $T^*N$, a convex symplectic four-manifold (fiberwise radial Liouville field), [Usher, Corollary 1.2](https://arxiv.org/abs/0808.1592) bounds this ordinary capacity by displacement energy. Compactly supported displacements in $T^*\Omega$ extend by identity to $T^*N$ with the same cost. Thus [Irie, Theorem 1.1](https://arxiv.org/abs/1106.2199), applied to the open base, gives a dimensional constant times the inradius. The distance to the boundary is at most the ambient diameter by first exit along a shortest path to a point of the complement.

Irie uses $U_\delta=h_\delta^{-2}-(2\delta)^{-2}$ with a fixed smooth distance cutoff. The additive constant leaves the orbit equations unchanged. Section 3 gives the compactness argument for the nonconstant limit in $H^1$, applied to loops in Proposition 3.1(ii). In unit-period variables, using the unshifted penalty, the constant energies $e_\varepsilon$ tend along the convergent subsequence to a positive value $e$ as the penalty contribution vanishes. Normalizing to energy $1/2$ rescales the period by $\sqrt{2e_\varepsilon}$ and the penalty coefficient to $\varepsilon/(2e_\varepsilon)$, which tends to zero. Thus the approximation itself supplies admissibility. The separate capacity route above is optional. We adapt [Irie's loop construction, Section 5.2](https://arxiv.org/abs/1403.1953) by joining three truncated escape points directly inside a hyperbolic ball. The gain is the strict inequality in (1).

## 2. Geometry

Work in one lift $O\subset\mathbb H^2$. It projects bijectively to $\Omega$ by simple connectivity, and its closure is compact. Local boundary collars lift smoothly. Equivalently, the closure of a smooth domain retracts into its interior by moving the collar inwards, so the inclusion of the closure also lifts. Write $d(x)=\operatorname{dist}(x,\partial O)$ and $r=\max d$. A shortest segment to the boundary lies inside up to first contact, so this is the intrinsic inradius as well. The open ball of radius $r$ at a maximizing point $x_0$ embeds in the surface. Hence $2\pi(\cosh r-1)\le4\pi(g_0-1)$ by area. Strict inequality $P(r)<6r$ is immediate for positive $r$.

A triangle with its three vertices in the closed ball of radius $r$ has perimeter at most $P(r)$. One can move the vertices to the circle in succession without decreasing the perimeter. Indeed distance to any point is convex along geodesics in $\mathbb H^2$ (off the point the Hessian in the transverse unit direction is $\coth$ of distance, and along a geodesic through the point one gets absolute value). Replace each interior vertex by the better endpoint of a chord. For three boundary vertices the angular gaps in cyclic order sum to $2\pi$. Each chord has length $2\operatorname{arsinh}(\sinh r\sin(\theta/2))$ at angular gap $\theta$, by the hyperbolic cosine rule. This function is concave on $[0,2\pi]$ by composition. Jensen's inequality proves the bound including coincident vertices. Balls are geodesically convex by the same distance convexity.

## 3. A family of loops reaching the wall

Use time interval $\mathbb R/\mathbb Z$, and set
$$
 K(\gamma)=\tfrac12\int |\dot\gamma|^2,\qquad
 A_\varepsilon=K-\varepsilon\int U(\gamma).
$$
Fix small $\varepsilon>0$, put $\delta=\varepsilon^2$, and let $X=\{d\ge\delta\}\subset O$. This is a compact smooth surface with boundary for small $\delta$. Triangulate $X$ finely and take a barycentric subdivision so each closed vertex star has ambient diameter at most $\delta$. Color each new vertex by the dimension $0,1,2$ of its original simplex. Every small triangle has one of each color.

For vertex $v$ choose any nearest $b_v\in\partial O$. For $x$ in its star,
$$
 d(x)\le \operatorname{dist}(x,b_v)\le d(x)+2\delta .
$$
With barycentric coordinate $w_v(x)$ and deformation parameter $0\le s\le1$, move from $x$ toward $b_v$ a distance
$$
 s\min(3w_v(x),1)(d(x)-\delta).
$$
This gives one point per color. A missing color gives $x$. The definitions agree across edges because a disappearing coordinate gives zero displacement. Join the points in color order and back by shortest geodesics. The whole triangle stays in the closed ball of radius $d(x)-\delta$ about $x$, hence inside $O$, even in a table with inward bays.

Run this loop at constant speed starting at color zero, denoting it by $F(x,s)$. This is continuous into $H^1$ even across a collapsed side. Where the total length stays positive, the time of each vanished side tends to zero and velocities converge off the limiting breakpoints with a common bound $P(r)$. If the perimeter tends to zero, so does the speed. In particular $K(F)\le P(r)^2/2$. At $s=0$ and on $\partial X$ the loops are constant at $x$. At $s=1$ some coordinate is at least $1/3$, so one point has boundary distance at most $3\delta$. For a time $\delta/(1+P(r))$ thereafter, distance is at most $4\delta$ by the speed bound. Consequently
$$
 A_\varepsilon(F(x,1))\le P(r)^2/2-
 \varepsilon/[16\delta(1+P(r))]<0
$$
for sufficiently small $\varepsilon$. The entire parameter boundary has negative action.

## 4. Linking and a critical loop

Consider continuous maps $G:X\times[0,1]\to H^1(S^1,O)$ agreeing with $F$ on the parameter boundary. For every such map there is a loop going through $x_0$ at time zero with $K=k=r^2/8$. Indeed, in plane coordinates consider
$$
 (x,s)\longmapsto (G(x,s)(0), K(G(x,s))).
$$
Its mod-two degree at $(x_0,k)$ is one. On the bottom it is $(x,0)$ and on the sides it is also $(x,0)$. A top loop based at $x_0$ must have length at least $r-3\delta>r/2$ since it visits the collar. Thus its kinetic energy exceeds $k$. To see the degree explicitly, homotope the last coordinate on the boundary to $2ks$ by linear interpolation. The target is avoided throughout. Then homotope the top evaluation to $x$ by straight interpolation in plane coordinates, keeping the rim fixed. The resulting boundary map is that of $(x,2ks)$ with one regular preimage.

Such a loop of energy $k$ has length at most $r/2$ and stays where $d\ge r/2$. It has action at least $k/2$ for all sufficiently small $\varepsilon$. Therefore
$$
 k/2\le c_\varepsilon:=\inf_G\max A_\varepsilon(G)\le P(r)^2/2.       \tag{2}
$$

Here are the compactness details for this minimax. Take global plane coordinates on $\mathbb H^2$ and the Euclidean $H^1$ norm on loops. On the compact closure all metric coefficients and first derivatives are bounded and the metric is uniformly positive. The open loop space carries a smooth action. Let $Y$ be a smooth vector field equal to $-\nabla d$ near the wall, cut off in the collar. Then $dU(Y)=2d^{-3}$ there and is bounded elsewhere. For every $\eta>0$ one has $U\le\eta\,dU(Y)+C_\eta$. Testing the action differential on $Y\circ\gamma$ gives
$$
 \varepsilon\int dU(Y)\le C K+\|A_\varepsilon'\|\, C(1+\sqrt K).
$$
In an action-bounded sequence with derivative tending to zero this bounds $K$, by using $K=A_\varepsilon+\varepsilon\int U$ and absorbing $\eta C K$. For fixed $\varepsilon$ the potential integrals are then bounded. A sequence approaching the wall is impossible. From a point of minimum distance $a$, distance after time $t$ is at most $a+C\sqrt t$, and the integral of $(a+C\sqrt t)^{-2}$ over a fixed short interval diverges as $a\downarrow0$.

Take a uniformly and weakly $H^1$ convergent subsequence. Testing the derivative against the coordinate difference from its limit gives strong $H^1$ convergence. The differentiated metric term is bounded by a constant times $K$ times the uniform difference, the potential term also tends to zero, and the principal term controls the squared derivative difference by weak convergence and ellipticity. Thus the Palais–Smale condition holds. For clarity, if there were no critical loop at (2), the gradient norm would be bounded below on a narrow positive action strip about that level. Negative gradient divided by its squared norm with a smooth cutoff on the strip has bounded speed in $H^1$. It cannot leave the loop space in finite time while in the strip, by the same wall divergence for a bounded $H^1$ path. Its flow lowers a near-minimizing family below $c_\varepsilon$ while fixing the parameter boundary, a contradiction. The critical loop solves $\nabla_t\dot\gamma=-\varepsilon\nabla U$ smoothly and has positive action, so is nonconstant.

## 5. Limit and admissibility

For these critical loops the preceding estimates bound both $K$ and $\varepsilon\int_{\{d<a_0\}} d^{-3}$ uniformly as $\varepsilon\downarrow0$, for a fixed sufficiently thin collar of width $a_0$. By Hölder there,
$\varepsilon\int U=O(\varepsilon^{1/3})$ including the bounded contribution off the collar. Hence the constant mechanical energy satisfies
$$
 E_\varepsilon=K+\varepsilon\int U=c_\varepsilon+o(1).
$$
Pass to a subsequence tending to $E_*\in[k/2,P(r)^2/2]$. The speed is bounded uniformly. In coordinates the velocities have uniformly bounded variation, since $\varepsilon\int |\nabla U|$ is bounded by the collar estimate and the Christoffel term is bounded. Compactness in $L^1$ for bounded variation and the speed bound give strong $L^2$ convergence of the velocities after extraction, hence strong $H^1$ convergence of the loops. The limit has constant speed $\sqrt{2E_*}$ almost everywhere since $\varepsilon U$ tends to zero in $L^1$. Its period is one and its length lies in $(0,P(r)]$.

To verify the weak billiard conditions, extract a weak limit of the finite positive measures $2\varepsilon\,\mathbf 1_{\{d<a_0\}} d^{-3}\,dt$. It is supported on boundary contact times by uniform convergence. The integrated equation against each smooth periodic test field has this measure multiplied by the outward normal on the right, since $\nabla U$ points outward there. Terms off the collar vanish. Strong $H^1$ convergence gives the kinetic term, and density gives the identity for $H^1$ fields. Away from the support the limit is a geodesic. The velocity has both one-sided limits by bounded variation. At an isolated support time its jump is a nonzero inward normal impulse, which preserves the tangential component and reverses the normal one by equality of the one-sided speeds. This proves the required reflection statement without any assumption of isolated contact times in general.

These trajectories project to the original table. If energy $1/2$ is desired, reparametrize the approximating loop by $t\mapsto t/\sqrt{2E_\varepsilon}$. This replaces the wall coefficient by $\varepsilon/(2E_\varepsilon)\to0$ and makes the period $\sqrt{2E_\varepsilon}\to\sqrt{2E_*}>0$, with the normalized loop unchanged. Thus the orbit is admissible in the specified sense, proving (1).
