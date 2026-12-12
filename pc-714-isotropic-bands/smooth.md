# Smooth data, finite dependence and an order-independent prediction gap

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Companion to [Band energy and nonlinear transfer](proof.md). Written with OpenAI Codex. Proposed proof for review.

## 1. Statement

Assume the same whole-space inputs as [the localization lemma, §1](localization.md). Fix a desired lower bound on the initial Reynolds number. Work first at viscosity one. There exist a **single** smooth radial band filter $\phi$ away from zero, a single elapsed time $T>0$ and constants $c>0$, $B<\infty$ with the following property for **every finite** $N\ge2$.

There are two laws of unforced bounded smooth mild solutions on $[0,T]$ on $\mathbb R^3$. Each path is unique among bounded mild solutions from its datum. Each path law is homogeneous, isotropic including reflections and spatially mixing. Each initial law is finite-range dependent. The initial fields have deterministic bounds on all derivatives for each fixed $N$, with no common derivative bounds required as $N$ increases. They meet the prescribed Reynolds lower bound. The laws satisfy [the four bounds (1) in the enclosure theorem](enclosures.md) on this interval with the **same** $B$, independent of $N$.

All joint velocity moments at any spatial points at the initial time agree through order $N$. Yet at $T$, each of the band energy and cumulative nonlinear input differs between the laws by at least $c$. The future longitudinal correlations consequently differ somewhere. The same conclusion holds at any fixed positive viscosity by the scaling in [the main proof, §6](proof.md), changing the fixed constants and filter if necessary.

In particular, for any chosen finite order, any single-valued rule based on all initial moments through that order has worst-case error at least $c/2$ for either target separately on this class. The order can be arbitrarily large. The initial laws vary with the order, and the dependence ranges can grow. This is a minimax statement across laws. It does not say that the infinite sequence of moments of a **fixed** bounded smooth initial field law fails to specify it.

Here is why spatial mixing requires a further argument beyond the interpolation in [§7 of the main proof](proof.md). A random choice between several entire homogeneous flows may leave a common variable detectable at arbitrarily large distances. We instead choose independently inside separated large regions. We interpolate the initial fields **before** solving the full equation. All the approximate fields used for comparison below are replaced by genuine coupled viscous solutions.

## 2. Isolated clusters and smooth comparison flows

Fix $M$, then $R$, in the periodic construction of [§3 of the main proof](proof.md). Use $\alpha=0$ and the two periodic endpoint paths $U_{\rm per},V_{\rm per}$, the latter with parameter $b$ at the even sites. Take $T=t_*<1$ and the band $\phi$ of (3) there. With a uniform phase, the band differences in the order $V_{\rm per}$ minus $U_{\rm per}$ are $d>0$ for energy and at least $d$ for cumulative input. Starting at $s>0$ and observing at elapsed time $T$, these differences converge to the same respective quantities as $s\downarrow0$. This follows from (1) there and filtered continuity at zero. Work with $s+T<1$.

Use the retained Poisson balls of radius $S$ from [§4 of the main proof](proof.md), of occupied fraction $p_*=1/(27e)$. Set $a_0=1/4$. Within a single ball centered at the origin, initially in frame coordinates, retain only periodic sites with centers of norm $\le a_0 S$. Use the independent uniform phase on $[0,D)^3$ to translate the sites and the labels together. Apply the localization lemma to this finite cluster in otherwise empty space using the two parameter assignments. Call the resulting solutions $U_S,V_S$. The notation suppresses the phase. The fields at time $s$ are smooth and bounded, uniformly in $S$ and phase at fixed $s$. They satisfy (6) of the main proof uniformly since it used only separation and uniform local norms.

For fixed $N,s$ make the following list of whole-space trajectories on $[0,T]$, with time measured from the new smooth start.

* Two trajectories $U_S(s+\cdot),V_S(s+\cdot)$.
* The small-data trajectories from the grid $x_i V_S(s)+y_j(U_S(s)-V_S(s))$ of [the main proof, §7](proof.md), $0\le i,j\le N$.

Take $s$ sufficiently small below. Each comparison trajectory $W$ is bounded on this interval by a constant that may depend on $s,N$, uniformly over cluster sizes and phases. For the grid, the initial local $L^3$ norms tend uniformly to zero, while the initial suprema are bounded at fixed $s,N$. Local bounded existence, followed by small-data smoothing as in §7, gives the asserted bound. The same argument gives bounded spatial derivatives of every fixed order uniformly at fixed $s,N$ by starting with the smooth fields. Alternatively differentiate the mild formula, estimating the highest derivative by a linear Volterra inequality with kernel $C(t-r)^{-1/2}$ and bounding lower derivatives inductively. Constants at fixed $s,N$ need not be small.

We use the following locality fact for bounded flows. For a family with a common finite supremum bound up to $T$, if the initial fields converge to zero locally uniformly about a sequence of observation points, then the velocities converge to zero there locally uniformly on $[0,T]$. The same holds for the difference from a second uniformly bounded solution when the initial differences converge to zero. Indeed, in the norm $\sup_{0\le t\le T}e^{-kt}\|f(t)\|_\infty$ the operator on a difference with the two given flows as coefficients has norm at most $C\sup\|W\|_\infty/\sqrt k$ by [kernel estimate (3)](localization.md). Take this below $1/2$. The heat differences converge locally uniformly by Gaussian tails. Each fixed iterate of the linear integral operator preserves this convergence by the $O(1/L)$ spatial tail of the kernel and time integrability. The remaining iterates are bounded by a geometric series. Local convergence of the first spatial derivatives follows by bounded second derivatives and finite differences.

Consequently every comparison trajectory tends uniformly to zero where the distance to the core ball $B_{a_0S}$ tends to infinity, as $S\to\infty$ at fixed $s,N$. For the initial data use §7 of the localization lemma compared with the empty configuration at time $s$, then take the finite list of linear combinations and use the bounded-flow fact. Similarly, at points inside that ball whose distance to its boundary tends to infinity, the two endpoint trajectories approach their respective full periodic comparisons at the current phase, locally uniformly on $[0,T]$. All these statements are uniform over the phases and positions under the specified distance conditions, by applying the arguments to any contrary sequence.

## 3. A linear solenoidal cutoff with uniformly small error

The isolated smooth data have noncompact tails. Here is a linear cutoff which allows independent placement without losing **exact** moment identities. For each datum $f=W(0)$ take a fixed smooth radial cutoff $\chi_S$ equal to one on $B_{S/3}$ and supported strictly in $B_{S/2}$, with derivatives on scale $S$. The divergence defect $g=\nabla\chi_S\cdot f$ has integral zero and
$$
 S\|g\|_\infty+S\|\nabla g\|_\infty=o(1)
$$
at fixed $s,N$, by the preceding exterior estimates.

On $Q_S=(-S/2,S/2)^3$, choose a smooth nonnegative one-dimensional bump $\beta$ of mass one supported strictly inside this coordinate interval, scaled from a fixed bump. Write $g_1(x_2,x_3)=\int g\,dx_1$ and $g_2(x_3)=\int g_1\,dx_2$. Take as three components of $H$ the primitives from $-\infty$ in the respective coordinate of
$$
 g-\beta(x_1)g_1,\qquad
 \beta(x_1)[g_1-\beta(x_2)g_2],\qquad
 \beta(x_1)\beta(x_2)g_2 .
$$
Each integrand has zero integral in its own coordinate. Thus $H$ is smooth, supported strictly in $Q_S$, and $\operatorname{div}H=g$. Rescaling to the unit cube gives
$$
 \|H\|_\infty\le CS\|g\|_\infty,\qquad
 \|\nabla H\|_\infty\le C(\|g\|_\infty+S\|\nabla g\|_\infty).
$$
Hence $C_S f=\chi_S f-H$ is a linear solenoidal truncation supported inside $B_S$ since $\sqrt3/2<1$. Its difference from $f$ tends to zero in the uniform $C^1$ norm. Use this map in each local frame before transporting to the physical sites. Its lack of intrinsic rotational symmetry is harmless since the frames are independent and Haar distributed. The same cutoff acts on every member of the list for the given cluster.

## 4. Matching, coupling and the pressure error

For the first law independently choose at each retained center the $U$ endpoint with weight $1/(1+m_c)$ or a grid member with weight $c_{ij}^-/(1+m_c)$. For the second law use $V$ or a grid member with respective weights $1/(1+m_c)$ and $c_{ij}^+/(1+m_c)$. Here the interpolation coefficients and $m_c$ are exactly as in [§7 of the main proof](proof.md). The choices are independent of all phases, frames and locations. Form the physical initial field $f_*$ by summing the transported $C_S f$ on the retained balls.

Condition on the center configuration, phases and frames. In any one ball the interpolation identity holds for products of at most $N$ linear observations after truncation and transport, by linearity. Observations across distinct balls factor conditionally by independence. The exterior is zero. This proves equality of the initial moment tensors through order $N$, with arbitrary spatial observations at points, also after removing the conditioning. The initial fields are smooth, incompressible and bounded with bounded derivatives for the fixed choices of $s,N,S$. Their laws have dependence range at most $8S$ by the local construction. They are homogeneous and isotropic.

For a deterministic marked configuration define an approximate trajectory $w$ equal in each radius-$S$ ball to the corresponding transported **uncut comparison trajectory** $W$ and zero elsewhere. No smoothness across the boundaries or solenoidality of $w$ is assumed. We prove
$$
 \|w-e^{t\Delta}f_* -B_{\rm NS}(w^{\otimes2})\|_{L^\infty([0,T]\times\mathbb R^3)}
 \longrightarrow 0
 \tag{1}
$$
as $S\to\infty$ at fixed $s,N$, uniformly over configurations. Here $B_{\rm NS}$ is the bilinear integral applied to a tensor, denoted by $B$ in [the localization lemma](localization.md).

To evaluate the residual at a point inside a ball compare with that ball's whole-space trajectory. On the ball the tensors agree exactly and the initial data differ uniformly by $o(1)$ by §3. For points outside that ball within distance $S/8$ of the observation point there can be no other ball, and the whole-space comparison is uniformly $o(1)$ there by §2. For an observation point outside all balls compare with zero. Any balls met within $S/8$ of that point contribute only their outer parts, again uniformly $o(1)$. The heat kernel has mass one. The derivative kernel costs $C(t-r)^{-1/2}$ on the small near errors. Beyond $S/8$ the heat tail vanishes uniformly on $[0,T]$ and the derivative kernel has integrated tail $O(T/S)$ by (3) of the localization lemma. All input suprema are bounded independently of $S$ at fixed $s,N$. These arguments include the projected pressure contribution and give (1).

There is an exact solution $u=w+z$ with $\|z\|_\infty=o(1)$. Indeed the equation for $z$ has as source the negative residual in (1), with remaining terms $B_{\rm NS}(w\otimes z+z\otimes w+z^{\otimes2})$. Use the exponentially weighted norm of §2 with $k$ fixed sufficiently large depending on the bound for $w$, so the linear operator has norm below $1/4$. The quadratic term costs at most $C e^{kT}/\sqrt k$ times the squared weighted norm, a fixed constant at this stage. On a ball of twice the residual norm the map is contractive for large $S$ and maps the ball into itself. The vanishing residual yields the desired estimate also without the weight. The equation for $u$ gives exact solenoidality and the prescribed trace. Bounded mild uniqueness follows from the linear difference estimate in §2. Smoothness at positive time follows by the same smoothing as in [the main proof, §7](proof.md), and smoothness at the initial time by the smooth bounded datum and differentiated mild equation. All derivative bounds may depend on $S,s,N$. Measurability follows by iteration; spatial covariance follows by uniqueness. Thus the true path laws remain mixing factors of the marked Poisson process. There is no separate random choice in the evolution from the given smooth field.

## 5. A lower bound uniform in the order

Write $p_0=p_*a_0^3=1/(1728e)$. This is the probability of observation in an inner radius-$a_0S$ ball. The probability of being within distance $\sqrt S$ of such a boundary tends to zero by the shell estimate in [§5 of the main proof](proof.md). Conditional on the endpoint choice in this inner region, the current periodic comparison has uniform phase. At a typical point outside the inner balls the corresponding comparison is zero. By §2 and (1), truncating the filter kernels first and then increasing their truncation radii, the energy and integrated dissipation from endpoint choices converge to the periodic values times $p_0/(1+m_c)$. More explicitly, take the conditional expectation multiplied by the indicator that the origin lies in an inner ball with that endpoint mark. Off the inner balls and away from their boundaries the filtered velocity and filtered gradient converge uniformly to zero. At the boundaries uniform bounds at fixed $s,N$ suffice. For the time integral use dominated convergence. This proves the same comparison for the integrated input by the balance law, including the initial term.

On the inner-ball grid event of probability $p_0m_c/(1+m_c)$, the contributions are bounded in absolute value by a constant times that probability, with the constant independent of $s,N$ in the limit $S\to\infty$. Indeed the grid trajectories have a uniform local $L^3$ bound by small-data contraction, and endpoint trajectories a uniform local $L^2$ bound. The cut comparison on disjoint balls thus has a uniform local $L^2$ bound, and so does the exact field by choosing its supremum error below one. The filtered velocity and gradient are uniformly bounded by summation against the rapid kernel tails. Use the same bounds for the balance law terms on this event, without assuming homogeneity of the conditional laws.

For either observable $G=E_\phi(T),I_\phi(T)$ the above estimates give
$$
 \limsup_{S\to\infty}
 \left|\Delta G-\frac{p_0}{1+m_c}\Delta G_{{\rm per},s}\right|
 \le C\frac{p_0m_c}{1+m_c},
 \tag{2}
$$
where $\Delta$ means second law minus first and the right comparison uses the shifted periodic endpoint flows. For each $N$ choose $s$ small enough that the shifted differences exceed $3d/4$, that the grid data are sufficiently small, and that $m_c$ and $C m_c$ are at most $1/4$ and $d/8$ respectively. Then take $S$ sufficiently large but finite. Both gaps exceed $c=p_0 d/4$, independent of $N$. The order of limits is essential: no uniform bounded-flow lifespan for arbitrary pasted data is postulated.

The same endpoint comparison holds for the initial squared speed at fixed $s,N$ by local uniform comparison, using boundedness at this fixed stage. Grid contributions are nonnegative. In the limit $s\downarrow0$ after the large-$S$ comparison the endpoint means tend to the periodic initial mean square speed by strong local trace. Thus for each $N$ both initial mean square speeds can be made at least $p_0/2$ times that periodic mean square speed. Taking $M$ large enough **at the outset** using the marker bound of [§6 of the main proof](proof.md) gives the desired Reynolds lower bound with slack. This adjustment precedes fixing $R,T,d$.

## 6. Common bounds across the smooth examples

Here $|v|_*=\|v\|_{2,1}$ is the uniform local $L^2$ norm. We show that increasing $N$ need not force any of the four constants in [the enclosure theorem](enclosures.md) to diverge. Use fixed $M,R$ and make $S$ large enough at each step.

The endpoint data have a uniform spatial $|h|^{1/2}$ modulus in this norm by §2 of the enclosure proof. For the difference at time $s$, the scaled difference estimate used for (6) of the main proof gives
$$
 |U_S(s)-V_S(s)|_*\le C s^{1/4+\delta},\qquad
 |\nabla(U_S(s)-V_S(s))|_*\le C s^{-1/4+\delta}.
$$
The difference therefore has spatial modulus $C s^\delta |h|^{1/2}$ by taking the smaller of the two translation bounds. Multiplication by $y_j\le s^{-\delta/2}$ preserves a common bound, as does the factor $x_i\le1$ on $V_S(s)$. The cutoff errors can be made below one in uniform $C^1$ at each stage. Any unit ball and its translate by $|h|\le1$ together see at most one support for large $S$. Hence the assembled initial fields have a common spatial modulus and local energy bound.

For the endpoint comparisons, uniformly in all stages at elapsed time $r>0$,
$$
 \sqrt r\,\|W(r)\|_\infty\le C,\qquad
 \|W(r)\|_{4,1}^2\le C r^{-1/4}
 \tag{3}
$$
by the estimates at $s+r$ in the localization lemma. For the grid comparisons use the uniform $L^3_{\rm uloc}$ and $r^{1/4}L^6_{\rm uloc}$ bounds of small-data contraction. Interpolation gives the second inequality. For the first, include $\sup_r\sqrt r\,\|W(r)\|_\infty$ in the small-data norm: the initial heat bound from local $L^3$ has cost $Cr^{-1/2}$, and the bilinear term is bounded by a constant times the product of the two weighted norms using
$$
 \int_0^r(r-q)^{-3/4}q^{-3/4}\,dq=C r^{-1/2}
$$
with one local $L^6$ and one supremum factor. Smallness therefore gives the bound on the same path by uniqueness in the weighted $L^6$ ball. These estimates pass to the cut comparison and to $u$ since its supremum error can be made below one.

In particular $|u^{\otimes2}(r)|_*\le C r^{-1/4}$. The spatial translation of the derivative kernel has $L^1$ difference at most $C\min(t^{-1/2},|h|t^{-1})\le C|h|^{1/2}t^{-3/4}$. Thus the mild correction has uniform spatial modulus $C|h|^{1/2}$ by integration of $(t-r)^{-3/4}r^{-1/4}$. The heat part retains the initial modulus. Restarting the mild formula gives the time modulus $C|t-s|^{1/4}$ as in §2 of the enclosure proof. Together with the already established local energy bound these are all four assertions, for a single finite $B$.

The limiting argument uses neither smooth nonuniqueness nor the preservation of mixing under taking a limit of laws. Every counterexample at finite order uses a fixed finite block scale. The compact enclosure procedure remains pointwise in the prescribed input law; a uniform single-valued prediction over all the smooth laws from a fixed order is a different requirement.
