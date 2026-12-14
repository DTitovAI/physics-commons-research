# A signed interval argument for rough Glimm–Lax solutions

Denis Titov · Independent researcher · 14 December 2026 · PC-1664

**Revised proof proposed for independent mathematical scrutiny.** No expert verification or priority claim. The proof below is self-contained apart from the cited classical and published inputs. It does not depend on the correctness of [the earlier local approximation criterion](https://github.com/OpenRSI-Foundation/physics-commons/issues/922).

## Question and claim

Use [the Physics Commons formulation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1664) and [Cheng, Faile and Krupa (CFK), §1.1, Question 1](https://doi.org/10.1007/s00205-026-02232-1). The system on the line is $u_t+f(u)_x=0$ with two unknowns. Assume a $C^4$ flux near $d$, two distinct real characteristic speeds, and genuine nonlinearity of both fields there. For $a=\|u_0-d\|_\infty$ the class consists of entropy solutions with strong initial trace in local $L^1$, obeying for fixed system constants
$$
 \|u(t)-d\|_\infty\le C_0\sqrt a,\qquad
 {\rm TV}_J u(t)\le C_0(\sqrt a+|J|/t),\quad t>0.
$$
Here $J$ is any bounded interval. We use the inequalities for convex entropy pairs on the local state neighborhood as in the question. Use the maximum component norm for states and the induced spatial variation in the estimates below. Equivalent finite-dimensional norms only change the fixed input constants. Work with the locally $L^1$ time-continuous representative. On compact positive-time strips this follows from spatial BV and the equation by integrating the measure $-\partial_x f(u)$ in time. The initial trace gives the endpoint. Existence is the classical Glimm–Lax result.

**Proposed theorem.** For all sufficiently small $a$, with cap depending only on the system and class bounds, the solution in this class is unique. The evolution depends continuously on the initial datum in local $L^1$, uniformly on every bounded time interval, under that common cap. No variation or Sobolev condition on the initial datum is imposed.

**Mechanism.** A difference of potentials is $O(s)$ in sup norm at time $s$ for equal data. Its derivative can have large absolute integral. We test signed increments over unions of at most $N$ intervals and divide by $\sqrt N$. At the initial end this gives $O(\sqrt s)$. To propagate it we need amplification strictly below $\sqrt2$ on $[s,2s]$. We establish (15) with leading coefficient one using oriented boundary integrals. Two cuts of the discrepancy control the other terms in (15). The auxiliary evolutions are only used for a single short time step. Only the two given solutions continue to the next step.

## A. Change of space and a local restart

Translate the state and subtract the background flux. Use the right eigenbasis at zero in increasing order of speed, oriented so that $F_{i,ii}(0)>0$ for the resulting flux $F$. Write $F_{i,jk}=\partial_j\partial_k F_i$, $\lambda_i^0=\lambda_i(0)$. With $U_x=u$, $U_t=-F(u)$ normalize the Lipschitz potential by $U(0,x)=\int_0^x u_0(\xi)\,d\xi$. The distributional equation, simple connectivity and the trace give this potential. Take a fixed vector $\alpha$ and use
$$
 y=x+\alpha\cdot U(t,x),\qquad Z(t,y)=U(t,x),\qquad p=1+\alpha\cdot u.
$$
For small amplitude $1/2\le p\le 2$ and the map in space and time is bi-Lipschitz. Almost everywhere,
$$
 z=Z_y=u/p,\quad Z_t=-G(z),\quad
 G(z)=F(u)-z(\alpha\cdot F(u)),\qquad u=z/(1-\alpha\cdot z).
$$
In particular the transformed conservation law holds in distributions. An entropy pair $(\eta,Q)$ of the transformed law pulls back to
$$
 (p\eta(z), Q(z)+(\alpha\cdot F(u))\eta(z)).
$$
Indeed $pD_u z=I-z\alpha^T$ gives the entropy compatibility identity by differentiation and $D_u^2(p\eta)=p(D_u z)^TD_z^2\eta\,D_u z$. For the entropy inequality pull back nonnegative tests through the Lipschitz space map and approximate them in $W^{1,1}$ by nonnegative smooth tests. Strong local initial traces persist by uniform convergence of the maps on compact windows and their uniform inverse slope bounds, approximating the limiting profile by continuous functions in local $L^1$. The spatial variation bounds persist with changed constants.

At zero the transformed flux has the expansion
$$
 G_i(z)=\lambda_i^0 z_i+\tfrac12 D^2 F_i(0)[z,z]+
 z_i\sum_k \alpha_k(\lambda_i^0-\lambda_k^0)z_k+O(|z|^3).
$$
Set $\alpha_j=-F_{i,ij}(0)/(\lambda_i^0-\lambda_j^0)$ for $i\ne j$. The two choices use different components of $\alpha$. This kills both mixed coefficients and leaves the own-direction quadratic terms positive. There is no condition on either pure transverse coefficient. The transformed system still satisfies (GL). Relabel $y,z,G$ as $x,u,F$ until the return to physical space. Denote the other transformed solution by $v$, the potentials by $U,V$, and their difference by $W=V-U$.

### Precise restart input

We use [CFK, preprint, Definition 3.1, Lemma 3.1 and Proposition 3.1, equation (3.1)](https://arxiv.org/pdf/2601.01349#page=18) **on the transformed system**. Its weak comparison class requires small range, an entropy inequality for the specified strictly convex entropy, and the strong trace property along Lipschitz paths. Every positive-time translate here has all three. For the entropy use the pullback just proved. On each time slice the one-sided BV limits at the path exist. The essential one-sided sup errors on shrinking intervals tend to zero, hence so do their time integrals by bounded convergence. In particular no relation between the variation constant and the new time-slice amplitude has to be assumed. Choose a speed $L$ strictly larger than the information speed in (3.1), the semigroup propagation speed and the absolute wave speeds, leaving a fixed margin.

Scale time and space by the same $s>0$ to study $[1,2]$, dividing potentials by $s$. For any small $r>0$, by reducing the original amplitude cap the two solutions on the entire strip satisfy
$$
 \|z\|_\infty\le B r,\qquad {\rm TV}_J z\le A|J|+B r                         \tag{1}
$$
for fixed $A,B$. Here $z$ denotes either state on any slice. On a step of length $h=1/n$ choose a base interval of length at most a fixed multiple of $h$ and extend each initial slice on that interval by zero. For small $h$ and then small $r$ these are within the whole-line small-BV domain, including the two end jumps and the $L^1$ norm. In (3.1) the input error on the base of any backward cone lying inside this interval is zero. The two continuations, the given one and the local small-BV semigroup continuation of its own base, agree there. Use centered translated cones with positive terminal length, then exhaust the interior. Potential agreement follows by fixing the same constant on the base and using both derivatives.

Denote the constants in (1) for the given solutions by $A_0,B_0$. For all single-step constructions fix $A=3A_0$, $B=32B_0$, enlarging $A_0,B_0$ to at least one if needed. These constants cover the auxiliary data constructed in II.2. For these data we **construct** only local semigroup continuations, with no assertion that they belong to the Glimm–Lax class at later times.

## B. Finite approximation on a single step

Work on any compact trapezoid shrinking at speed $L$. Its base may be arbitrarily long. Use a fixed larger multiple of $h$ for small patch widths, for instance $8(L+2)h$, with centers spaced by $h$. Use one sampled piecewise constant approximation on a fine spatial mesh and the same deterministic Riemann solver across patches. The data may first be set to zero beyond a fixed surrounding interval. Strong convergence on compact intervals follows from BV. Sampling in a cell at a representative point preserves the variation bound on an interval enlarged by the mesh on both sides. All patch extensions by zero have initial norm at most $m=C(A,B,L)h$ after fixing $r\ll h$ and the mesh smaller than $r$.

The classical unshifted construction on each extended patch is finite on the step. The restrictions agree on overlap inside the propagation buffers. To see this already at finite mesh, follow the finitely many local events in time order in the overlap of the shrinking domains. Initial Riemann problems at shared jumps agree, no front enters across an inward moving side, and the same incoming states give the same outgoing pattern at each event. This yields a single pair of polygonal trackers on a neighborhood of the compact trapezoid, with each local estimate obtained on a small extension. Take a finite cover for each fixed base. Convergence on overlaps follows from small-BV convergence. The limit potentials are consistently normalized by their base values. All constants below are independent of the number of patches.

### B1. Variation and interaction sums on one extension

We spell out the details because a bound on unweighted crossings of an arbitrary curve by fronts of nearly equal speed would be problematic. Use classical two-family small-BV front tracking, for instance the Bressan–Colombo construction described by [Cheng, Faile and Krupa (CFK), Sections 5.1–5.2](https://arxiv.org/pdf/2601.01349). We use the classical, unshifted version. We use the established finite-front construction, convergence in local $L^1$ uniformly in time, and the standard small variation bounds. In this scheme the order of states on a rarefaction is monotone in its Riemann coordinate. Adjacent rarefactions of the same family have nondecreasing speeds. The grid speeds approximate the characteristic speeds on these fronts uniformly. Large shocks are exact, small blended compressions have size $O(\sqrt\nu)$ for grid size $\nu$. Thus for some $\eta\to0$ each front of family $k$, signed strength $a$ in Riemann coordinates and actual speed $s$ satisfies
$$
 |[z]|\le C|a|,\quad |[F]-s[z]|\le C\eta |a|,\qquad
 s\le\lambda_k(z^-)+C\eta .
$$
Here and below $[\,]$ means right minus left. The last inequality uses the Lax inequality for shocks. The grid produces only small rarefaction jumps. The states in both approximations have size at most $Cm$. Approximate initial data can be chosen finite and compactly supported.

We detail the variation bookkeeping. At a vertex put $I$ equal to the sum of products of absolute strengths over unordered approaching pairs of incoming waves, and $D$ equal to the sum over families of incoming absolute strengths minus the absolute value of the incoming signed total in that family. All different-family pairs meeting at the vertex approach, and like-family pairs with a negative member count. For a binary meeting write the incoming strengths as $a,b$. The signed outgoing totals by family differ from the incoming totals by $O(|ab|)$. This follows by composing the two wave maps and inverting the ordered Riemann solver. The error vanishes on either coordinate axis and their mixed second derivatives are bounded. Uniformity of these bounds for the blended curves follows from the cubic contact term in CFK (5.2)–(5.4), which absorbs the first two cutoff derivatives. The grid subdivision of a rarefaction has exactly its original total. More generally one can group incoming waves by family in increasing order of speed, swapping neighboring different families at quadratic cost, and combine same-family increments at quadratic cost. Two positive increments of the same family combine exactly. In a group containing negative increments the error of merging all increments into one is bounded by $C$ times the sum of products involving a negative increment, by the two-wave estimate and the semigroup law for positive increments. To see the latter directly, when a positive increment follows a positive accumulated strength there is no error, and when it follows a negative accumulated strength the latter is bounded by the sum of preceding negative sizes. Intermediate state errors propagate with factors at most $1+C|a|$ per subsequent map.

Consequently the change of total strength is $-D+O(I)$. The change in the usual approaching-pair potential is at most $-I+C\,\mathrm{TV}_{\rm waves}\, I$. Indeed outgoing waves in the solver do not approach one another, and the positive and negative totals in each family can separately increase by only $O(I)$. This also gives the small-variation bootstrap by adding a fixed large multiple of the potential to total strength. Summing yields
$$
 \sup_t \sum_\alpha |a_\alpha(t)|\le Cm,\qquad
 \sum I\le Cm^2,\qquad\sum D\le Cm .
$$
In particular the summed absolute changes of the total strength of any one family at vertices are $O(m)$. Initial Riemann fans are already included in the initial total.

### B2. Bounds at the scale of the amplitude

Normalize local Riemann coordinates $w$ by $w(0)=0$, $Dw(0)=I$ in the current eigenbasis. In (1) an analogous initial bound holds for $w$, changing fixed constants.

On such a whole-line small extension let $R$ be a bound for the state sizes, including intermediate ones, during a bootstrap. Wave strengths are increments of their own Riemann coordinate. Transverse increments are $O(|a|^3)$ on a front of strength $a$, including blended shocks. At a meeting with approaching product sum $I$, the error in each outgoing signed family total compared with its incoming signed total is at most $CR I$. The positive increase of each absolute family total is bounded by the same quantity. Indeed in Riemann coordinates the nonlinear remainder of a wave curve and its first two strength derivatives are bounded by $C|a|^3,C|a|^2,C|a|$ respectively, also on the cutoff strip by CFK (5.2)–(5.4). Compare [Bressan–Marconi–Vaidya (BMV), Lemma 2.1, (2.3) and (2.5)](https://arxiv.org/pdf/2505.00420#page=7). Their different-family bound is sharper. Here the weaker uniform order suffices.

Here is a direct argument for any number of incoming fronts. In Riemann coordinates denote a $k$ wave by $w\mapsto w+a e_k+g_k(w,a)e_{3-k}$. In addition to the strength bounds, $|D_w g_k|\le C|a|^2$ by tangency, smoothness and the cutoff being independent of $w$. Write $T_k$ for the sum of incoming $k$ increments. Every prefix sum of these increments is $O(R)$, since it differs from the actual coordinate change by transverse terms of total size $O(R^2 m)$. Freeze the input state of every $g_k$ at the leftmost incoming state. This costs at most $C R I$ in total. Each nonzero $g_k$ has negative increment, and its state shift costs at most $C R |a|$ times the total strength preceding it. Next replace the sum of frozen $g_k$ by the frozen $g_k$ at $T_k$. Each merger with prefix sum $p$ costs at most $C R |p a|$ by the bound on the second strength derivative, and costs zero for two positive increments. With $a>0$ and $p<0$, bound $|p|$ by the preceding negative total. Thus the sum again costs at most $C R I$. Finally evaluate the second outgoing wave on the state after the first, costing at most $C R |T_1T_2|\le C R I$. The end state calculated with the two totals is therefore within $C R I$ of the actual one. Uniform Lipschitz inversion of the ordered wave map proves the signed assertion. The triangle inequality gives the assertion about absolute strengths.

At first formation of a fan the absolute total for each family is at most the absolute jump of its Riemann coordinate plus $C r^2$ times the norm of the state jump.

This initial estimate only uses (1). At an initial grid jump, use that the inverse Riemann solver has a bounded derivative, so each of the two strengths is at most a fixed multiple of the full jump and the transverse error is cubic. For any observation point at time $t$ trace the two straight lines through it with speeds $\lambda_k^0\pm C(R+\eta)$ down to the base, where $\eta\le r$ is the grid speed error. Take $C$ large enough that every $k$ front in the extension lies strictly in this speed band. The interval between the lines shrinks forward. Its initial absolute $k$ mass is at most
$$
 C_1r+C_2 A (R+\eta)h+C R^2 m .                                      \tag{2}
$$
This follows from (1), the initial Riemann fans and the mesh enlargement. Total absolute $k$ strength exiting either side is bounded by (2) plus $C R\sum I$ by the creation estimate. In the half-line to the left of the faster line all crossing $k$ fronts enter. Its signed $k$ sum changes by at most that exit budget plus $C R\sum I$. At both times the signed sum differs from the actual $w_k$ value by at most $C R^2 m$ due to transverse increments, since the far left state is zero. Thus, for the maximum over the extension, including the states adjacent to vertices,
$$
 R\le C_3 r+C_4 A(R+\eta)h + C_5 Rm^2+C_6R^2 m .                      \tag{3}
$$
Use generic endpoints off fronts and one-sided limits for other states. The small-BV estimate has already given $R\le Cm$. Fix $h$ small enough that all right hand coefficients multiplying $R$ can be absorbed. This gives $R\le C' r$ with fixed $C'$.

Widening an arbitrary interval backward with the same band gives the same bound as (2) plus $C A |J|+C R\sum I$ for its internal absolute $k$ mass. In particular, throughout the step,
$$
 |u|+|v|\le C r,\qquad
 \sum_{\alpha:\ x_\alpha(t)\in J,\, k_\alpha=k}|a_\alpha(t)|\le C_H r
                  \quad (|J|\le H r) .                               \tag{4}
$$
The length multiplier $H$ can be any fixed number after reducing $r$ if necessary. The estimates apply to either tracker on each patch. They are used only on this step.

## C. Two path inequalities

For a reference tracker and family $i$ use $j=3-i$. Let $M_l$ be the sup norm of the component $W_l$ in the shrinking trapezoid of the step and $M=\max M_l$. These refer to the limit potentials. The calculation for a path may be made on one small extension containing its full backward cone with a margin, by the spatial construction above. On an arbitrarily long base its constants are the same. The integration estimates below apply on every subarc, including subarcs cut short at a meeting. They use the same fixed bound on total variation on the extension.

For the normal flux calculation define a canonical speed $s^*$ for each wave increment. For a positive increment take the average of the characteristic speed along the rarefaction in its Riemann coordinate. For a negative increment use the exact shock speed at that starting state and strength. Then $|s-s^*|\le C\eta$ on all fronts. Consider the signed weighted sum
$$
 B_z(b)=\sum_{\alpha\text{ left of a cut}} |a_\alpha|(s^*_\alpha-b)
$$
for $b$ bounded and fixed at a vertex. At a vertex strictly to the left of the cut the change is $O(I+D)$. Here is the bookkeeping. The summand is Lipschitz in the starting state with constant $C|a|$ and uniformly Lipschitz in the signed strength. For two positive increments of the same family it is additive by the integral formula. For two negative increments the composition defect is $O(|ab'|)$ for strengths $a,b'$ since it vanishes on both axes and has bounded mixed derivative on the negative quadrant. Opposite signs cost at most a constant times the smaller absolute size by Lipschitz continuity, in addition to any composition error. Sum these cancellation costs using the telescoping absolute deficit $D$. Swapping different families costs $O(|ab'|)$ by the starting-state Lipschitz bound. Replacing the ordered totals by the actual Riemann solver costs $O(I)$ as above. These estimates do not sum a grid error over the number of interactions.

### C1. Two estimates along the same polygon

For any interior terminal point of interest, choose nearby generic endpoints in the reference tracker $u^\nu$. Trace backward with speed
$$
 b=\dot\chi=\lambda_i(u^\nu)+\tau_\nu,\qquad 
 \tau_\nu>C\eta,\qquad \tau_\nu\to0 .
$$
Take the tilt generic for the finite collection of speeds. At an $i$ front the velocity on the left is strictly larger than the front speed. In backward time one cannot reach the front from the left. If it is reached from the right it can be continued across to the left. At a $j$ front both relative velocities have the same fixed sign by strict separation. This constructs the path, with at most one crossing per straight front segment. Endpoints that would hit vertices can be avoided. In fact on every fixed itinerary the location at an earlier time is piecewise affine in the endpoint with nonzero slope, the successive crossing factors being ratios of nonzero relative velocities of the same sign. The number of itineraries is finite. The path stays inside the trapezoid.

Each family therefore crosses the cut in a fixed direction. The strength to one side changes monotonically at that family's crossings, apart from the vertex budget just proved. This gives
$$
 \mathrm{TV}_t z+\mathrm{TV}_t b\le Cm,\qquad z=u^\nu(t,\chi(t)).
$$
In particular this holds in the presence of shocks, without tracing a classical characteristic through a shock.

On the comparison tracker $v^\nu$ use a translated path $\chi+w$ with a generic small constant $w$. For this path a front can cross in either direction. Use the sum $\sum_{x_\alpha<\chi+w}|a_\alpha|(s^*_\alpha-b)$. At a crossing its change is at most
$$
 -|a_\alpha|\,|s_\alpha-b|+C\eta|a_\alpha|.
$$
At changes of path speed the total absolute cost is at most $Cm\,\mathrm{TV}_t b$. With the vertex bound and endpoint values this gives
$$
 \sum_{\rm crossings}|a_\alpha|\,|s_\alpha-b|
 \le Cm+C\eta\sum_{\rm crossings}|a_\alpha|.
$$
The last term need not be small on every path. Average over $|w|<\sqrt\eta$ in fixed scaled coordinates. On any finite slab the integral of the unweighted crossing sum over all $w$ equals
$\int\sum_\alpha |a_\alpha|\,|s_\alpha-b|\,dt$
by the one-dimensional area formula on segments. This is $O(m)$ on a unit time slab, so translations $w\to0$ exist with $\eta\sum_{\rm crossings}|a_\alpha|=o(1)$. Slabs can be scaled to unit time or one can take the mesh limit separately on each fixed slab. Avoid coincident vertices and corners throughout. Thus, with $y=v^\nu(t,\chi(t)+w)$,
$$
 \mathrm{TV}_t(F(y)-by)\le Cm+o(1).
$$
Here a crossing contributes at most $C(|s-b|+\eta)|a|$ by the flux defect estimate, and changes of $b$ cost at most $Cm\,\mathrm{TV}_t b$. The analogous bound for $z$ follows directly from its trace variation. Put $G=F(y)-F(z)-b(y-z)$. Then
$$
 \|G\|_\infty\le Cm,\qquad \mathrm{TV}_t G\le Cm+o(1).                 \tag{C1}
$$

### C2. Square integral of the normal flux

On each of the two extensions, integrate the tracker in space from the far left and choose its additive constant to match the prescribed initial potential in the limit. The time derivative off the fronts is minus the flux plus a partial sum of the front residuals, of size $O(\eta m)$. This follows by differentiating the polygonal integral in a time interval between consecutive vertices, including all moving interfaces on the left. The potential is continuous at the fronts and at vertices. Local uniform convergence of potentials on the patch follows from convergence of these small-BV extensions in $L^1$ uniformly in time and finite propagation. One can equivalently use equi-Lipschitz compactness and identify both limiting derivatives and the base constant.

For $P(t)=V^\nu(t,\chi(t)+w)-U^\nu(t,\chi(t))$ one has $P'=-G+O(\eta m)$ almost everywhere and $\sup |P_j|\le M_j+o(1)$ on any relevant subarc by the vanishing shift. Integration by parts against the BV function $G_j$ gives
$$
 \int G_j^2\,dt\le (2\|G_j\|_\infty+{\rm TV}\,G_j)\sup|P_j|+o(1)
 \le C m M_j+o(1).                                                       \tag{C2}
$$
Taking the one-sided endpoint values does not change this bound.

### C3. The ordinary sup estimate and the signed estimate

Put
$$
 \Gamma_j=\frac{u_j+v_j}{2}\big((v_j-u_j)\,dx-(F_j(v)-F_j(u))\,dt\big)
$$
on the common plane of the two finite trackers after translation. A translation in the argument of one tracker is equivalent to the negative translation of its graph. Normalize the tracker potentials by their own base values, so the clipped paths use the values of the same limiting $W$ up to uniform $o(1)$. A precise simultaneous translation rule is given in Part II. Estimate (16), needed to prove (15), is derived here ahead of the crossing budget. The symbol $G$ below denotes the path normal flux from (C1), and $k_i(z)$ is the off-diagonal component of the left eigenvector normalized by its $i$ component being one. In particular
$$
 k_i(z)=-\frac{\partial_jF_i(z)}{\partial_j F_j(z)-\lambda_i(z)}.
$$

Put $c_i=F_{i,jj}(0)/(\lambda_j^0-\lambda_i^0)$. For an upper estimate at a right endpoint use the reference path of the $u$ tracker as above, writing $z=u^\nu$, $y=v^\nu$ along that path. Shift one tracker generically as detailed below. Set $\Delta=y-z$, $G=F(y)-F(z)-b\Delta$ with $b=\lambda_i(z)+\tau_\nu$. Both states are $O(r)$. The left row coefficient satisfies
$$
 k_i(z)=-c_i z_j+e_i(z),\qquad
 |e_i(z)|\le C r^2,\quad |D e_i(z)|\le C r .
$$
Indeed the mixed second derivative vanishes. The expression
$$
 G_i-c_i\frac{y_j+z_j}{2}G_j
 =(G_i+k_i(z)G_j)-\frac{c_i}{2}\Delta_j G_j-e_i(z)G_j
$$
is at least $c|\Delta_i|^2-Cr |G_j|^2-e_i(z)G_j-O(\tau_\nu r)$ for some fixed $c>0$. To see this, the terms before the last have the expansion
$$
 \tfrac12 F_{i,ii}(0)\Delta_i^2+\tfrac12 F_{i,jj}(0)\Delta_j^2
 -\tfrac{c_i}{2}(\lambda_j^0-\lambda_i^0)\Delta_j^2
 +O(r|\Delta|^2+\tau_\nu r).
$$
The two transverse quadratic terms cancel. In row $j$, the secant diagonal entry minus $b$ stays bounded away from zero while the off-diagonal entry is $O(r)$. Hence $|\Delta_j|\le C(|G_j|+Cr|\Delta_i|)$. Absorb the resulting $O(r)|\Delta_i|^2$ error into the positive remaining square. The bound is pointwise away from fronts.

For any part of that path from time $a$ to time $b'$ the conclusion is
$$
 W_i(b',\chi(b'))-W_i(a,\chi(a))\le
       c_i\int_\chi\Gamma_j+C r M+o(1),                              \tag{16}
$$
where $M$ is the maximum primitive discrepancy on the piece. Indeed along the path the one-form evaluates to $-(y_j+z_j)G_j/2$ times $dt$. Use (C1)–(C2) for the squared normal flux and integration by parts on $e_i(z)G_j$. The variation of $e_i(z)$ along the reference path is at most $C r\,\mathrm{TV}(z)$. The error in the primitive identity vanishes as the mesh tends to zero on the fixed bounded domain. Using the $v$ tracker as reference gives the lower estimate with the error subtracted. Interchanging the two solutions flips both $W$ and $\Gamma_j$. **The one-form is common to both path choices.**

For a crude bound on the line integral on a single path use the reference trace $z$ once more. In absolute value its integral is bounded by
$$
 \left|\int z_j G_j\,dt\right|+\tfrac12\int |\Delta_j G_j|\,dt+o(1).
$$
The first term costs at most $Cm M_j+o(1)$ by integration by parts in $P_j$ of (C2). In the second term use $|\Delta_j|\le C(|G_j|+Cr|\Delta_i|)$. To avoid losing a term independent of $M$, retain a positive multiple of $\Delta_i^2$ in the preceding lower bound for $G_i-c_i (y_j+z_j)G_j/2$. More precisely the right hand side of (16) can be decreased by $c\int\Delta_i^2\,dt$ by the same derivation before dropping the good term. Absorb $Cr|\Delta_i||G_j|$ by this term and a constant times $G_j^2$. For the lower estimate interchange the solutions. Equations (C1)–(C2) now give
$$
 M\le M_0+C m M,\qquad M\le 2M_0,                                     \tag{S}
$$
where $M_0$ is the base sup and $h$ is fixed small enough. To take the supremum, apply the path argument separately up to any interior point in the trapezoid, send the mesh to zero, and use continuity at the boundary. In particular (S) is uniform under any relative shifts tending to zero in the construction, since it is an estimate of the limiting potentials.

## Part I. Crossing bounds on the same step

### I.1. Algebraic waves

The use of signed Hugoniot comparison waves and weights for approaching fronts builds on [Bressan, Liu and Yang, *L¹ Stability Estimates for n × n Conservation Laws*](https://archive.ymsc.tsinghua.edu.cn/pacm_download/474/11489-Tong_Yang_2.pdf). The thin window for a single family is motivated by the shift budget of BMV, Lemma 3.2. We need the following finite-difference normal flux bound for pairs of solutions.

Compare two trackers $u,v$ in such a short piece. They may be shifted by a generic vanishing translation relative to one another. At a regular point join $u$ to $v$ by a 1-Hugoniot segment followed by a 2-Hugoniot segment **for either sign**, including the expansion shock continuation. This is an algebraic coordinate system for differences only. The inverse function theorem gives smooth dependence near zero. Normalize the displacement of segment $k$ as $m_k R_k$ with $(R_k)_k=1$, the other component $O(r)$, and denote its speed by $b_k$. Here are the extension and derivative details. For the averaged matrix $A(p,q)=\int_0^1 DF((1-t)p+tq)\,dt$ take the local eigenpair $(\Lambda_k,\mathcal R_k)$ with the same normalization on component $k$. Define $H_k(p,m)$ by $q=p+m\mathcal R_k(p,q)$ using the implicit function theorem at zero. Then $\Phi(p,m)=H_2(H_1(p,m_1),m_2)$ has $D_m\Phi(0,0)=I$ and $D_p\Phi(0,0)=I$. The inverse $m(p,q)$ has derivatives $-I,I$ at $(0,0)$. The two segment speeds are $\Lambda_k$ evaluated on their own endpoints. They are symmetric in those endpoints and $\Lambda_k(p,p)=\lambda_k(p)$, hence each endpoint derivative at the equal zero states is $\tfrac12 D\lambda_k(0)$. Write
$$
 v-u=\sum_k m_k R_k,\qquad F(v)-F(u)=\sum_k b_k m_k R_k .
$$
The sum $\sum |m_k|$ is uniformly equivalent to $|v-u|$. At a physical $k$ front of either tracker, let $s$ be its speed and define $N_l^\pm=(b_l^\pm-s)m_l^\pm$ for left and right traces (minus on the left). Write $U_l=|N_l^-|+|N_l^+|$ and let $j$ denote the other family. Subtract the normal flux identities at the two sides. The physical residual is $O(\eta|a|)$ and $R_l$ changes by $O(|a|)$. Uniform invertibility gives
$$
 |[N_l]|\le C |a|(U_j+U_k+\eta).                                     \tag{5}
$$
In particular $U_j\asymp |m_j^-|+|m_j^+|$ by strict speed separation.

We use the four comparison densities $p_l^\pm=(\pm m_l)_+$ with transport fluxes $b_l p_l^\pm$. Write $B_l^\pm=(b_l-s)p_l^\pm$ for their relative fluxes at the physical front, using $L,R$ for the traces when needed. Put $[B]=B_R-B_L$. The desired positive-divergence bound is
$$
 [B_l^\pm]\le C|a|(U_k+U_j+\eta).                                      \tag{6}
$$
For $l=j$ this follows from (5) by clipping, since $b_j-s$ has fixed sign on both sides. For $l=k$ we will also need a weighted estimate.

### I.2. Orientation and the sign change

Let $\zeta=+1$ for a front of $u$ and $\zeta=-1$ for a front of $v$. At either side $d$ and the opposite side $e$ we have
$$
 b_{k,d}-s=\zeta c_d m_{k,e}+O(|m_{j,e}|+\eta),\qquad c_d\ge c_*>0.  \tag{7}
$$
Freeze the two physical endpoints. For a front of $u$ the free state is $v=\Phi(u_e,m_e)$. For a front of $v$ solve $\Phi(u,m_e)=v_e$ for the free state $u$. At $m_e=0$ the pair at side $d$ is the pair of physical endpoints in one of the two orders. On a true shock its algebraic solver contains just the one wave, also in reverse, by symmetry of the averaged matrix and local invertibility. Thus $b_{k,d}=s$. Blended and rarefaction fronts have both state jump and speed error $O(\eta)$, so in all cases the intercept error is $O(\eta)$. Remove $m_{j,e}$ at cost $C|m_{j,e}|$. At the zero background with coinciding endpoints, varying $m_{k,e}$ changes the free state in direction $\zeta e_k$. In the solver on side $d$ the transverse strength has zero derivative in this direction at the diagonal, by the derivatives of $m(p,q)$ above. The derivative of $b_{k,d}$ is therefore $\zeta\,\partial_k\lambda_k(0)/2$. By continuity the oriented derivative is uniformly positive on a small neighborhood. Integrate that derivative along the $m_{k,e}$ segment to get (7).

Use the oriented variables $x=\zeta m_{k,L},\ y=\zeta m_{k,R}$, $l=b_{k,L}-s,\ d=b_{k,R}-s$. The two fluxes in this orientation can be interchanged relative to their original labels. Set
$$
 B_+(x,l)=x_+l,\quad B_-(x,l)=(-x)_+l,\quad
 J_\pm=B_\pm(y,d)-B_\pm(x,l),\qquad H=|J_+|+|J_-|.
$$
Use $H$ in the rest of Part I only for the absolute jump sum just defined. Then $|y-x|\le A_f=C|a|$, $|x|,|y|\le R_f=C r$. Moreover $y\ge x-C\eta$. At a compression this follows with zero error, since a negative increment of the physical $k$ coordinate increases $m_k$ for a front of $u$ and decreases it for a front of $v$. This derivative sign holds uniformly by the normalized eigenbasis, smooth inverse wave map and tangency of the blended curves. At a rarefaction it follows from $|a|\le C\eta$. Equation (7) says $|l-c_L y|,|d-c_R x|\le E_0=C(U_j+\eta)$ with $0<c_*\le c_L,c_R\le C_*$. Consequently, with $E_f=E_0+2C_* C\eta$,
$$
\begin{array}{ll}
x,y\ge0:\ l,d\ge-E_f, & x,y\le0:\ l,d\le E_f,\\
xy\le0:\ l\ge-E_f,\ d\le E_f .
\end{array}
$$
For the reverse crossing $x\ge0\ge y$ both $|x|,|y|$ are at most $C\eta$. No sign assumption on a wave from the other family enters these implications.

The following two bounds include either zero trace:
$$
 J_\pm\le |yd-xl|+A_f E_f,\qquad
 |xl|+|yd|\le xl+yd+2H+4R_f E_f .                                     \tag{8}
$$
For like signs one part vanishes and the other changes by at most $|yd-xl|$. Each of $xl,yd$ is bounded below by $-R_f E_f$. For opposite signs both strength magnitudes are at most $A_f$. The two one-sided bounds on $l,d$ give $J_\pm\le A_f E_f$ directly. Also $H=|xl|+|yd|$ since the traces use disjoint parts. This proves (8). Its first inequality gives (6) by (5). The second will account for all sign changes by the integral of the absolute divergence. In particular, replacing $xl+yd$ by $|xl|+|yd|$ without this cost is unjustified.

### I.3. Integration

On a trapezoid of height at most $h$ shrinking at speed $L$, contained in a small extension, let $D_0$ be the base integral of $\sum_l|m_l|$. Let $D$ be its largest time-slice integral. Define
$$
 X=\sum_{\rm fronts}\int |a| U_j\,dt,\qquad
 Y=\sum_{\rm fronts}\int |a| U_k\,dt,\qquad E=\eta\int\sum |a|\,dt ,
$$
where $k$ is the physical family and $j\ne k$. Use only the front pieces in the trapezoid. All bounds below have constants independent of the grid. In particular $E\to0$ on a fixed patch. In I.3 alone, put $P$ equal to the total positive divergence of the four comparison masses with flux $b_l p_l^\pm$. Equations (5)–(6) give
$$
 P\le C(X+Y+E),\qquad D\le D_0+P .
$$
Their total negative divergence is at most $D_0+P$ as well, since the shrinking boundaries allow only outflow. These balances are direct integration on finitely many polygons. The physical vertices and the isolated intersections of the two trackers carry no point mass in these divergences.

**Different families.** For each comparison mass of family $j$, weight its density and flux by the sum of absolute strengths of the $k$ fronts it approaches within the trapezoid. These are all $k$ fronts to its right if $j$ is faster, to its left otherwise. The weight is at most $Cm$. At a $k$ front its jump contributes $-|a|U_j/2$ after summing the two signs of the mass. Indeed the flux product jump is the arithmetic mean of the weight times the jump of the relative flux, plus the weight jump times the arithmetic mean of that flux. The second term has this sign because the speeds are strictly separated. The first term costs at most $CmP$ in total. At a physical vertex the weight can increase by at most $CI$ for almost every spatial position. The sum of these costs against mass is at most $Cm^2 D$. Exits of physical fronts through the sides only decrease the weight. Integrating the weighted balance gives
$$
 X\le Cm(D_0+P)+Cm^2D .                                               \tag{9}
$$

**Same family.** For comparison family $k$ and sign $p=\pm1$, weight by each physical $k$ front's absolute strength only on the side from which the front lies in direction $\zeta p$, within distance $K r(t_{\rm end}-t)$ of it. Take $K$ larger than the uniform bound on $|b_k-s|/r$, using (4) at every point in the patch and $\eta\le r$. At the moving outer edge of each weight interval the contribution is nonpositive. For instance the edge on the left moves at speed $s+K r>b_k$ and the weight jumps up there. The edge on the right moves at $s-K r<b_k$ and its jump is down. Generic $K$ avoids persistent edge coincidences with fronts. The weights sum to at most $C r$ by (4), applied with fixed interval-length multiplier $2Kh$. Each physical vertex raises the weight at almost every spatial point by at most $C r I$ by B2. This costs at most $C r m^2 D$ in total. All edge calculations are additive even for overlapping windows.

At a physical front the product jump that uses the weight jump times the mean relative flux, summed over both mass signs, is exactly
$$
 -\tfrac{|a|}{2}(xl+yd).
$$
Indeed the weight jump for each original sign $p$ is $-\zeta p |a|$. By (8) this term is at most $-|a|U_k/2+|a| H+2|a|R_f E_f$. The two divergence budgets give
$$
 \sum_{\rm fronts}\int |a|H\,dt \le C r(D_0+2P).                       \tag{10}
$$
This uses $|a|\le C r$ and the fact that $H$ at each front is the sum of absolute jumps of the two corresponding relative fluxes, whether or not the comparison sign switches. The mean weight times the flux jump costs at most $C rP$ in total. Initial weighted mass is at most $C rD_0$. Integration gives
$$
 Y\le C r(D_0+P+X+E+m^2D).                                             \tag{11}
$$

For clarity about the constants let $C_*$ dominate the fixed constants in $P\le C_*(X+Y+E)$ and in (9). With $S=D_0+E+P$, (9) gives $X\le 2C_*mS$ for $m\le1$. Equation (11) gives $Y\le C' rS$ after fixing $h$. Choose $h$ first to make $2 C_*^2m<1/4$, then $r$ small enough that $C_* C' r<1/4$. Thus $P\le S/2+C_*E$. We obtain
$$
 D+P+X\le C(D_0+E),\qquad Y\le C r(D_0+E).                          \tag{12}
$$
The constants used to absorb the term in $m$ in (9) depend only on a fixed state neighborhood, the flux and the small-BV estimates.

### I.4. The common one-form

For each $j$ define in the tracker plane
$$
 \Gamma_j=\frac{u_j+v_j}{2}\big((v_j-u_j)\,dx-(F_j(v)-F_j(u))\,dt\big).
$$
The integral on each horizontal slice in absolute density is bounded by $C r D$. The exterior derivative is concentrated on fronts. A $k$ front contributes at most
$$
 C|[z_j]|\,(U_j^{\rm phys}+Cr\,U_{3-j}^{\rm phys})+C r\eta |a| 
$$
per unit time, where $z$ is the jumping tracker and the fixed-component convention $U_l^{\rm phys}=|N_l^-|+|N_l^+|$ applies here regardless of which front is jumping. This is the product jump identity, the decomposition into $R_l$, and the physical normal-flux error. If $k=j$, the first cost uses $Y$. If $k\ne j$, $|[z_j]|\le C r |a|$ by tangency to the $k$ axis at zero. Thus
$$
 |d\Gamma_j|(\text{trapezoid})\le C r(D_0+E).                       \tag{13}
$$

To sum these bounds use the grid of B, now with base radius $(L+2)h$ for each smaller integration trapezoid and larger patches for construction. Intersect with the large trapezoid. Both sets of sides move inward at speed $L$ and the top remains covered. The bases have bounded overlap. For a fixed region the sum of the mesh errors tends to zero. The horizontal cost on any subset of any slice is bounded by $C r D_0+o(1)$ in the notation where $D_0$ now means the total ordinary base $L^1$ discrepancy. Linear equivalence between algebraic strengths and norm is used only for the error terms. We obtain a uniform $L^1$ bound $C D_0$ at the top in the limit. The estimate for $|d\Gamma_j|$ is used directly on the finite trackers before taking limits.

## Part II. The signed estimate and the two cuts

### II.1. Common paths and cancellation

Use $W=V-U$ for the limiting potential difference. From now on $P$ denotes a functional of increments. Define
$$
 P_N(g;J)=\max_{i=1,2}\sup_{\mathcal I}
       \left|\sum_{[a,b]\in\mathcal I} (g_i(b)-g_i(a))\right|,
 \qquad
 P(g;J)=\sup_{N\ge1} P_N(g;J)/\sqrt N .                              \tag{14}
$$
Use at most $N$ disjoint intervals in $J$, allowing shared endpoints. In particular $P_1$ is the largest component oscillation. Constants in the potentials are irrelevant for these functionals.



Write $D_0=\int_{\rm base}|v-u|$ on the base of one step and $M_0=\|W\|_{\infty,\rm base}$, using the maximum component norm. For any fixed $N$ we claim
$$
 P_N(W_{\rm top})\le P_N(W_{\rm base})+
                 C r(D_0+N M_0).                                   \tag{15}
$$
There is no multiplicative constant on the first term. We can choose the initial constants freely.

We apply (16) on the finite trackers before taking a supremum. Use separate nearby generic terminal points for strictly ordered endpoints, with a positive margin in space. Choose the family $i$ and the sign of the tested sum. For a positive sum use the upper path based on $u$ at every right endpoint and the lower path based on $v$ at every left endpoint. For a negative sum swap the assignments. Initially draw each path in its own reference tracker all the way to the base. Then replace $v^\nu(t,x)$ by $v^\nu(t,x+w)$, translating the $v$ paths by $-w$ as well. This gives a single common pair, including a single $\Gamma_j$, for all the path estimates.

For a fixed list of at most $2N$ paths the summed exceptional term from C1 averaged over $|w|<\sqrt{\eta}$ is bounded by $C N m\sqrt{\eta}$. For a translated reference path the other tracker sees the opposite offset, with the same bound. There is a positive-measure choice with error at most twice this average. Omit the finitely many exceptional offsets for coincident polygon sides or incidences with vertices in the other tracker. Terminal order is preserved for small enough mesh. The shifted pair has a limiting base integral $D_0$ by local $L^1$ convergence and translation continuity. The relation between the shifted approximation and the given potentials at every path endpoint, including moving meeting points, is uniform on the compact domain by C2. The total error for the fixed list tends to zero.

Going backward in time, stop any two adjacent paths at their first meeting and remove the pair. Continue with the remaining ordered endpoints. A simultaneous multiple meeting is handled by adjacent pair removals. At each meeting the endpoint potential contributions cancel, because equal values at consecutive positions have opposite signs and removing two preserves the signs of all remaining endpoints. The sum on the base is a signed sum over at most $N$ intervals. Between meeting times the paths are exactly the lateral boundaries of the union $E(t)$ of the intervals they delimit.

We give the moving-interval calculation directly. Write $\Gamma_j=A\,dx-B\,dt$ on the finite tracker plane and $I(t)=\int_{E(t)}A(t,x)\,dx$. Away from the finite event times (front vertices, intersections, corners and endpoint meetings), cut each interval at all internal fronts. A constant-density cell between edges of speeds $l,r$ contributes $(r-l)A$ to $I'$. Add and subtract $B$ at the two ends of every cell. Summing leaves
$$
 I'(t)=\sum_{\rm endpoints}\epsilon_\chi(\dot\chi A-B)(t,\chi(t))
      +\sum_{\rm interior\ fronts}([B]-s[A]),\qquad
 \epsilon_{\rm right}=1,\quad\epsilon_{\rm left}=-1.                    \tag{G}
$$
In fact at an internal edge the two cell terms are $s A_L-B_L$ and $-(s A_R-B_R)$, giving precisely the displayed defect. The density is bounded and the polygonal fronts have only point vertices. The interval unions before and after each pair deletion coincide up to null sets at the meeting. Hence $I$ is continuous and piecewise affine with no event jumps. There are no persistent incidences of a path with a front by the tilt and offset choices.

Integrate (G). The oriented sum of the line integrals in (16) equals $I_{\rm top}-I_{\rm base}$ minus the integrated interior defects. Each front element occurs at most once, since the active intervals have disjoint interiors. Both horizontal terms are bounded by the horizontal estimate of I.4, and (13) bounds the integrated absolute defects. For a negative tested sum negate the entire boundary identity. Using (12)–(13), passing to the mesh limit for each finite family and only then taking the supremum gives on the piece
$$
 P_N(W_{\rm top})\le P_N(W_{\rm base})+C r(D_0+N M).
$$
Here $M$ is controlled by $2M_0$ by (S). Approximate terminal endpoints at the boundary or shared by adjacent intervals by strictly ordered interior endpoints and use continuity. Thus (15) holds for the entire step. The estimate on $|d\Gamma_j|$ is summed over spatial patches. The endpoint pairing and oriented sum are global, so no factor for the number of patches multiplies the leading term.

### II.2. Two truncations at the base

Let $g=W_{\rm base}$ with $g$ zero at the left end and $P=P(g)$ on that interval. If $P=0$ the data coincide there and positive-time uniqueness suffices. For $a>0$, traverse the base from the left, making a cut whenever the maximum component change from the last cut reaches $a$. Add the right endpoint. Let $g^a$ interpolate the cut values linearly. For $n$ completed changes, at least $n/4$ witness the same coordinate and sign, with disjoint interiors, so $na/4\le P\sqrt n$. If $n=0$, the full change is bounded by $P$. Thus, in component norms or with absolute constants for the vector versions,
$$
 \|g-g^a\|_\infty\le2a,\qquad
 \mathrm{TV}(g^a)\le C(P^2/a+P). 
$$
For very large $a$ the $P$ term from the final incomplete interval would be inconvenient. Use instead the constant continuation from the last cut on that interval. This retains the sup bound and gives
$$
 \mathrm{TV}(g^a)\le C P^2/a .                                        \tag{17}
$$

For each complete cell, $(g^a)'$ is the average of $v-u$ there. The resulting auxiliary state $u+(g^a)'$ satisfies (1) with constants independent of $a,N$. Indeed on an interval $J$ the spatial variation of averages over cells wholly inside $J$ is bounded by the variation of $v-u$ there. Sample one independent uniform point per cell and use convexity and ordering. The two possibly cut cells and the constant final continuation add at most $6\|v-u\|_\infty$, since they leave at most three extra jumps between means or from a mean to zero, each of size at most $2\|v-u\|_\infty$. Use the essential variation on the interior and take one-sided limits at endpoints. Therefore the auxiliary state has sup norm at most $3B_0r$ and variation at most $3A_0|J|+15B_0r$. The two end jumps for a zero extension add at most $6B_0r$. This justifies the fixed constants of A. No bound on the total number of cells enters the local slope.

### II.3. Single-step estimate

Fix $0<\kappa<1<K$. For this one $N$ set
$$
 a=\kappa P/\sqrt N,\qquad b=K P/\sqrt N .
$$
Insert the two auxiliary states $u+(g^a)'$ and $u+(g^b)'$ in the comparison, with corresponding potential values on the base $U+g^a$ and $U+g^b$. Only increments on the step base matter. The telescoping identity for the four potentials holds at the top, regardless of their additive constants.

* The pair with difference $g-g^a$ contributes at most $4C \kappa P\sqrt N$ at the top, since (S) controls the sup norm on the step.
* The pair with difference $g^b$ contributes at most $C P\sqrt N/K$ by (17) and the crude $L^1$ bound.
* For the middle pair the base sum is bounded by $P_N(g)+C(\kappa+K^{-1})P\sqrt N$. Its base supremum is at most $2(a+b)$, and its initial derivative has $L^1$ norm at most $C P^2(1/a+1/b)$. Thus (15) costs an additional $C r(\kappa^{-1}+K)P\sqrt N$.

Consequently, for each prescribed $\epsilon>0$ we may first choose the two cut constants so that $C(\kappa+1/K)<\epsilon/2$, then reduce $r$ so that $Cr(1/\kappa+K)<\epsilon/2$. Here $C\ge 1$ dominates all fixed comparison constants and does not depend on the cut parameters. For example, for $0<\epsilon\le1$, choose $\kappa=\epsilon/(8C)$, $K=1/\kappa$, and $r\le\epsilon\kappa/(8C)$ in addition to the earlier restrictions. We obtain
$$
 P(W_{\rm top})\le (1+\epsilon) P(W_{\rm base}) .                      \tag{18}
$$
The mesh limit was taken for fixed $N$ and fixed endpoints. No uniform choice of mesh or approximants over all counts is needed. The state radius and the factor in (18) are uniform in $N$.

## Part III. The initial time and stability

Choose $n\ge1$ first large enough for B, C and Part I, with $h=1/n$, using the a priori input bounds including both auxiliary states. Split the scaled interval $[1,2]$ into $n$ equal parts. Apply (18) with $\epsilon=1/(5n)$, reducing the amplitude cap once for these fixed choices. Reconstruct the two cuts from the true states at the start of **each** step and discard both auxiliary states at the end. The given pair again satisfies (1) at the next step by its own class bounds. All step estimates are made on consecutive slices of the same shrinking cone. The same signed functional is used throughout with no equivalence factors between steps. By Bernoulli's inequality
$$
 (1+1/(5n))^{-n}\ge(1-1/(5n))^n\ge4/5 .
$$
Thus the amplification on the doubling interval is at most $5/4$. Scaling back multiplies the potentials, and hence $P$, by the same factor at both ends. These estimates do not depend on the starting time or the diameter of the base.

Use a cone with fixed terminal interval $J$ at $T>0$, enlarged at speed $L$ into the past. On its slices $J(t)$ put $P_t=P(W(t);J(t))$ as in (14), with $W$ the difference of the two normalized transformed potentials. We have
$$
 P_{2s}\le \tfrac54 P_s,\qquad 0<s\le T/2 .
$$
For identical initial data the potentials agree at zero. Their time derivatives are bounded, so $\|W(s)\|_{\infty,J(s)}\le Cs$. The spatial variation of $W$ is bounded by $C|J(s)|$ since its derivative is the difference of two bounded states. Therefore
$$
 P_s\le\sup_{N\ge1}\frac{\min(2CNs,C|J(0)|)}{\sqrt N}
 \le C_{J,T}\sqrt{s}.
$$
In the following limit use a fresh index $k$, independent of the fixed step count $n$. Iteration from $s=T2^{-k}$ yields
$$
 P_T\le C_{J,T}\sqrt T\,\left(\frac{5}{4\sqrt2}\right)^k .
$$
This tends to zero. Thus the transformed states agree by differentiation in space. To fix the spatial constant, the transformed conservation law gives $W_t=0$ almost everywhere once the states coincide for all positive times. The initial potentials agree. Hence $W=0$, the inverse spatial maps agree, and so do the original solutions.

## Continuity

For data converging in local $L^1$, their original normalized initial potentials converge locally uniformly. The transformed initial potentials do too, since the initial maps fix the origin and their inverse slopes are uniformly bounded. For a compact observation window in transformed coordinates, write $D$ for the maximum initial transformed potential difference on the base of its enlarged cone. For each $0<t\le T$, $s=t2^{-k}$, the same proof gives
$$
 P_t\le C_{J,T}(5/4)^k\sqrt{D+T2^{-k}} .                              \tag{19}
$$
First choose $k$ large, then let $D$ tend to zero. Thus the spatial oscillations of both components of $W$ vanish locally uniformly in time. For times bounded away from zero, approximate its spatial derivative by cell averages as follows. On an interval of length $B'$ take at most $1+B'/\ell$ equal subintervals of lengths at most $\ell$. The $L^1$ cost of replacing the difference of the two states by its cell averages is at most $\ell$ times its total variation. The absolute integral of the averages is at most $C(1+B'/\ell)$ times the component oscillation bound for $W$. First pass to the sequence limit and then take $\ell\downarrow0$. This gives strong local convergence uniformly on $[\tau,T]$ for every $\tau>0$.

To recover absolute potentials, integrate the equation for $W_t$ against a fixed compactly supported nonnegative smooth function of spatial integral one. The means start at $O(D)$, change by at most $C\tau$ until $\tau$, and have derivative tending to zero in essential sup norm after $\tau$ by the state convergence and smoothness of the flux. Sending $\tau$ to zero and using the oscillation bound gives local uniform convergence of the transformed potentials, including their spatial constants. To pass back to the original variables write $U_1,U_2$ for the original normalized potentials and $Z_1,Z_2$ for their transforms. At equal original $t,x$,
$$
 |U_2-U_1|\le\|Z_2-Z_1\|_\infty+
          |\alpha|\,\|\partial_y Z_2\|_\infty\, |U_2-U_1| .
$$
The first supremum is on an enlarged bounded region by the uniform slope bounds in space and time. Take the cap so the last coefficient is below $1/2$. Apply the cell argument once more in the original variables for times away from zero.

Near zero work in the original coordinates. For any sufficiently small constant state $b$, relative entropy with respect to $b$ has density equivalent to $|u-b|^2$ and flux bounded by a common speed times that density. Testing its entropy inequality on cones gives
$$
 \int_J |u(t)-b|^2\le C\int_{J+[-ct,ct]} |u_0-b|^2 .
$$
For each fixed compact interval approximate the limiting initial datum by a finite interval step function with values in the small ball. Apply the inequality on each step to both evolutions. The sum over the added strips is bounded by a constant times the fixed number of steps times $t$, and the initial data converge in local $L^2$ by uniform boundedness. Make the approximation error small first, then the time range at zero small. This proves the required continuity uniformly on $[0,T]$.

## Scope

Only the specified two-family entropy class with the stated positive-time estimates is covered. Existence is a classical input. The one-dimensional ordered path calculation does not supply an argument for higher-dimensional flows. The analytical estimates are proposed for review. The formalized algebra and finite adversarial checks accompanying this text cannot validate the full PDE argument.

