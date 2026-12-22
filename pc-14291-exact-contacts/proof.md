# Continuity, periodic approximation and the excess of exact contacts

**A partial answer to [PC-14291](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14291).** We use curvature $-1$ and the full isometry group. The question of continuity and approximation at every radius appears in [Bowen, Michelen and Perkins, Question 62](https://arxiv.org/pdf/2607.23873#page=38). They suggest using property MD for the approximation. We implement this step with a loss of arbitrarily little radius, then give a separate fixed-radius criterion and a quantitative obstruction to discontinuity.

## Statements

Write $V_n(r)$ for ball volume, $\Lambda_n(r)=D_{\rm opt}(r)/V_n(r)$, and $\Pi_n(r)=D_{\rm per}(r)/V_n(r)$. These are centre intensities. For an invariant packing law $X$ of radius $r$ let $\rho(X)$ be its intensity. Its contact graph joins exactly those centres at distance $2r$. For any jointly invariant, possibly randomized subset $T$ of its vertices let $e(T)$ denote the intensity of the induced edges, with each edge counted once, and set
$$
 \xi_n(X)=\sup_T\{ e(T)-n\rho(T)\}\ge0.
$$
The empty set is permitted. The degree is bounded since disjoint radius-$r$ balls around neighbors fit in a ball of radius $3r$. All quantities are finite.

For every $r>0$ the following hold.

* In every dimension $n\ge2$, $\Lambda_n$ is nonincreasing, left continuous, and
$$ \Lambda_n(r+)\ \ge\ \rho(X)-\xi_n(X). \tag{1} $$
* In dimension three,
$$ \Lambda_3(r+)\ \le\ \Pi_3(r)\ \le\ \Lambda_3(r). \tag{2} $$
The left inequality holds even if periodic packings must come from finite covers of one fixed closed oriented hyperbolic three-manifold.
* Both assertions of PC-14291 hold outside a single at-most-countable set. They also hold at any particular radius if there are laws approaching the optimum with $\xi_3(X)\to0$. This includes an optimizer admitting an invariant assignment of every exact contact to one endpoint, with at most three assignments per vertex. Maximum contact degree six is a separate sufficient condition, since then $e(T)\le3\rho(T)$ for every $T$.
* In particular either a discontinuity or failure of periodic approximation at $r$ requires **every** optimizer to contain an invariant subpopulation of mean induced contact degree strictly above six. More precisely write $J=\Lambda_3(r)-\Lambda_3(r+)$. If $J>0$, every optimizer has subsets with $e(T)-3\rho(T)>J-\eta$ for every $\eta>0$. For any finite list of distinct radii in $[a,b]\subset(0,\infty)$ the sum of the intensity gaps $\Lambda_3-\Pi_3$ is at most $\Lambda_3(a)-\Lambda_3(b+)$.

This does not rule out positive excess at an optimal packing. No assumption on the graph's number of infinite components or amenability is needed in (1).

## 1. Intensity, limits and finite quotients

Use locally finite counting measures for the centres. Invariance makes the mean counting measure a constant multiple of volume. Disjoint interiors give coverage $\rho V_n(r)$, since a given point is on a sphere with probability zero. Orbits with a cocompact group of periods have coverage computed by averaging over a fundamental domain. For a nonempty periodic configuration here, its pointwise stabilizer is trivial if its centres span the space. They do span since they contain a cocompact orbit, which is a net, whereas a proper totally geodesic subspace is not. Fixing a finite spanning set pointwise therefore forces the identity. Local discreteness of the centres implies discreteness of the full stabilizer, and the lattice of periods gives it finite covolume. This checks the stronger stabilizer convention in PC-14291.

For radii bounded away from zero the spaces of centres are compact in the vague topology by uniform local counts and separation. At a limit of radii continued separation follows by testing disjoint neighborhoods of any two distinct limit points. Intensity is continuous for invariant laws on these compact spaces by integration against a continuous compactly supported function of integral one. This also proves attainment. Larger spheres impose stronger separation, so $\Lambda_n$ is nonincreasing. Taking an invariant limit from below gives left continuity. In particular $D_{\rm opt}$ is continuous except possibly at the countably many right jumps of $\Lambda_n$.

To prove (2), fix a torsion-free cocompact lattice $\Gamma$ in the orientation-preserving isometry group of $\mathbb H^3$. We use the following finite pattern consequence of [Frigerio, Löh, Pagliantini and Sauer, Proposition 3.10 and the proof of Corollary 3.11](https://loeh.app.uni-regensburg.de/preprints/parsimvol_asph.pdf#page=16). A finite measurable labeling of a probability-preserving $\Gamma$-action can be modelled in the distributions of names on any chosen finite set of group elements, to arbitrary total variation error, by a labeling of a finite $\Gamma$-set with uniform law. Indeed, for an ergodic action use weak containment in the profinite completion action and approximate the partition in measure by one from a finite quotient. The union bound controls errors on finitely many translates. One can adjoin an independent Bernoulli action before applying the ergodic statement if a free nonatomic realization is desired. The product remains ergodic by weak mixing and retains the original labels. Approximate a general ergodic decomposition in these finitely many probabilities by a finite mixture and use suitable copy counts of the finite models. Equivalently one may use property MD directly. Include any desired finite cover by taking the product with its coset action and keeping the original labels.

Fix $s>r$ and an invariant radius-$s$ law. Let $F$ be a relatively compact Borel fundamental region with null boundary. Record in each translate the list of centres in its copy of $F$ after rounding with a finite net inside $F$ to displacement less than $(s-r)/2$. These finite lists have uniformly bounded size. The support of the process has no pairs at distance less than $2r$, including between distinct translates. Only the finite set of neighbors with $d(\overline F,\gamma\overline F)\le 2r$ can conflict. Take the finite model above for the list at the identity and all these neighbors, using the convention that label $L(g^{-1}z)$ sits at cell $gF$ for model point $z$.

Erase all lists at cells involved in any pair at distance less than $2r$, or with an invalid internal list. The expected loss in the number of centres per cell is bounded by the list-size bound times the error probability of the local test, which tends to zero. The surviving count averages at least $\rho(X_s)\operatorname{vol}(F)-o(1)$. Some transitive component attains at least this average. Lift its labeling to $\Gamma$ to obtain a packing invariant under a finite-index subgroup, whose intensity is this component average divided by $\operatorname{vol}(F)$. This also works when the model has short relations because the test runs on all neighboring translates in the lift. Let the modelling error go to zero, maximize at $s$, then let $s\downarrow r$. This proves (2). Rounding a law with exact contacts directly at $s=r$ would invalidate this argument.

## 2. From excess to one-sided capacity

We use intensities for invariantly marked points, edges (located at their midpoints), and finite tuples. Sending a nonnegative invariant mass from one set of locations to another preserves the mean mass per unit volume. In hyperbolic space this mass transport identity follows by disintegrating the expected pair measure by distance. The invariant measure at each distance is a multiple of volume times uniform direction and is symmetric under exchanging the two locations. Truncation permits infinite range. In particular an injective relocation of retained vertices preserves their intensity.

Given $\eta>0$, we can discard vertices of intensity at most $\xi_n(X)+\eta$ so that every remaining contact can be assigned invariantly to one endpoint with at most $n$ assignments per vertex. Form a bipartite graph with one left node per contact and $n$ right slots per centre. Join each contact to all slots of both endpoints. Fix $k$. There is an invariant matching without augmenting paths of length at most $2k+1$. To see this, start empty. For every round use fresh independent continuous labels on the present short simple augmenting paths and simultaneously flip paths with minimum label among all paths meeting them. Local degrees and path lengths are bounded. Each candidate has a uniformly positive conditional probability of being selected. Each selected path reduces the unmatched left intensity by its own intensity, and changes at most $2k+2$ nodes. The summed expected intensity of changes is finite. Consequently the matching stabilizes locally almost surely. Any short augmenting path in the limit would thereafter have a uniformly positive chance to flip at every round, a null event. All independent marks here and below can be supplied conditionally on the original countable configuration.

Let $U$ be the unmatched left set, $u$ its intensity, $L_0=U$, $R_i=N(L_i)$. For $0\le i\le k$, all slots in $R_i$ are matched, by alternating reachability and the exclusion of short augmenting paths. Put $L_{i+1}=U\cup M(R_i)$, where $M$ sends a matched slot to its matched contact. These sets are nested. Each $R_i$ consists of all slots of the endpoint set $T_i$ of $L_i$. With $\rho$ extended to nodes by intensity,
$$
 \rho(L_{i+1})=u+n\rho(T_i)\ge u+\rho(L_i)-\xi_n(X).
$$
Thus $u\le\xi_n(X)+e(X)/(k+1)$. Choose $k$ large enough and remove one randomly chosen endpoint of every unmatched contact. Restrict the matching to the survivors and orient each remaining edge from its assigned vertex toward its other endpoint. Outdegree is at most $n$. This proves the claim.

## 3. Rigidity on the thinned graph

Independently remove vertices of the oriented graph with probability $p>0$, without changing edge orientations. Denote the remaining set by $S_0$. The thinning is auxiliary and $p$ can be arbitrarily small.

For each invariant subset $S$ under consideration let $R_S$ act from the square-summable tangent vectors at its vertices to square-summable real functions on its induced edges. On $xy$ this operator gives the first variation of the length $d(x,y)$, thus
$$
 (R_S v)_{xy}=-\langle v_x,u_{xy}\rangle-\langle v_y,u_{yx}\rangle,
$$
where $u_{xy}$ is the unit direction from $x$ toward $y$. The operator is bounded by the degree bound. For an equivariant orthogonal projection denote by $\tau$ the expected trace of its diagonal blocks per unit volume, using the respective vertex or edge locations. Let $P_S,Q_S$ project onto $\ker R_S$ and $\ker R_S^*$ respectively. Then
$$
 \tau(P_S)-\tau(Q_S)=n\rho(S)-e(S)\ge0. \tag{3}
$$
Indeed the partial isometry in the polar decomposition of $R_S$ sends the orthogonal complement of the first kernel isometrically onto the orthogonal complement of the second. Transport the squared Hilbert–Schmidt norms of its matrix blocks from vertices to edges. The outgoing and incoming traces give (3). The inequality follows by counting oriented edges at their tails. These constructions are measurable, for example by strong limits of $R_S(R_S^*R_S+\epsilon I)^{-1/2}$ with continuous functions approximated by polynomials on a fixed compact interval.

Starting with $S_0$, remove at stage $j$ the active set
$$ A_j=\{x\in S_j:\operatorname{tr}(P_{S_j})_{xx}>0\},\qquad S_{j+1}=S_j\setminus A_j.$$
Writing $S_\infty=\bigcap S_j$, we have $\tau(P_{S_j})\le n\rho(A_j)\to0$. By (3) both the capacity deficit and the stress trace $\tau(Q_{S_j})$ tend to zero. Induced edge intensities converge by bounded degree. A stress on $S_\infty$ extends by zero to any $S_j$ since the force remains balanced at every vertex. Consequently
$$n\rho(S_\infty)=e(S_\infty),\qquad \tau(Q_{S_\infty})=0.$$
A zero trace of a positive projection forces it to vanish almost surely, first on a countable cover by bounded regions and then on every coordinate.

On $S_\infty$ equality in capacity means that each vertex has its full $n$ outgoing edges inside $S_\infty$, almost surely. Fix the oriented graph before the independent deletion. Every infinite forward reachability set has probability zero of surviving intact. Since there are countably many vertices, the reachability set of any vertex in $S_\infty$ must be finite. A nonempty such set $C$ is forward closed and has exactly $n|C|$ internal edges. On this finite set the rigidity matrix is square and singular. An ambient Killing field moving at least one point supplies a nonzero vector in its kernel. There is therefore a nonzero left kernel vector, which extends to an equilibrium stress of finite support on $S_\infty$. This contradicts vanishing of the stress projection. Thus $S_\infty$ is empty almost surely. Both the thinning argument for infinite forward sets and the stress argument for finite ones are needed.

## 4. Turning the kernel into strict clearance

It remains to realize the removal order by actual movements of centres. For a fixed finite number $m$ of stages keep the vertices in $\bigcup_{j<m} A_j$. The discarded tail has intensity tending to zero. At each stage sample, conditional on the graph, a centred Gaussian vector field with covariance $P_{S_j}$. This means the finite-dimensional laws given by the indicated blocks. The sample need not be square-summable. Every edge variation vanishes almost surely since its variance is the corresponding diagonal of $R_{S_j}P_{S_j}R_{S_j}^*=0$. Almost surely the vectors are nonzero exactly at the active vertices. These simultaneous assertions use countability.

Consider a contact at its first active endpoint's stage, and write its endpoint velocities as $v_x,v_y$, using zero at an inactive endpoint. Under exponential motion for time $s$ the first derivative of the distance vanishes. For length $L=2r$ its second derivative is
$$
 \coth L\,(\|v_x^\perp\|^2+\|v_y^\perp\|^2)
 -2\,\operatorname{csch} L\,\langle v_x^\perp,\mathcal P_{yx}v_y^\perp\rangle ,
$$
where the superscript means perpendicular to the joining geodesic and $\mathcal P$ is parallel transport. This follows by differentiating $\cosh d=-\langle x,y\rangle_{\rm Lor}$ twice along the exponential motions. It is strictly positive unless both velocities are axial. In that exception the zero first derivative forces the same signed speed along the line, and both endpoints are active. The distance is then constant under this first motion.

All exceptional edges at one active vertex are on its single velocity line. After the first motion give each such vertex a second exponential displacement of scale $s^3$ with an independent isotropic normal vector in the space perpendicular to that line at its moved position, obtained by parallel transport from the initial position. These vectors are nonzero almost surely. The same second variation formula now gives strict separation on each exceptional edge. In fact the gap is of order $s^6$, since translation along the common line is an isometry and preserves the transported normal vectors. Nonexceptional edges have a positive gap of order $s^2$ before this correction.

Use times $s_j=t^{4^j}$ with $0<t<1$. Each centre moves only at its own stage. A later endpoint movement is $O(s_j^4)$ for fixed marks, smaller than the earlier quadratic gap. On an exceptional edge both endpoints have already moved at the same stage. Thus for each contact among the retained vertices its new distance is eventually greater than $2r+t^{7\cdot4^m}$. This assertion is pointwise in the marks and edges.

First discard centres whose displacement exceeds one. Then discard both endpoints of every violation of this last separation threshold. A vertex need only check original neighbors within distance $2r+3$. There are uniformly finitely many, and each original noncontact has a strictly positive initial gap. The intensity lost in this last operation tends to zero by bounded convergence on original vertices. All operations are invariant, and transport from original to final positions preserves surviving intensity. We have obtained a packing at radius $r+t^{7\cdot4^m}/2$. Let $t\downarrow0$, then $m\to\infty$, then $p\downarrow0$ and $\eta\downarrow0$. This proves (1).

## 5. Scope and the remaining question

Combine (1) and (2) and multiply by the continuous positive volume $V_3(r)$. At a zero jump one has both continuity and periodic approximation at precisely that radius. The finite-list assertion follows by summing the disjoint jumps of a monotone function. The obstruction refers to an invariantly selected subpopulation. A bound of six only on the mean degree of the entire packing would not justify applying the criterion to all subsets.

The argument cannot assert that an optimum with zero excess exists at every radius. It does not conclude that a high-degree core forces a discontinuity. In particular the countability result for radii with **attainment** by a periodic optimum in [Bowen and Radin](https://web.ma.utexas.edu/users/radin/papers/hyper.pdf) concerns a different question from equality with a **supremum** of periodic densities. The calculation here also makes no claim of MD in higher dimension.
