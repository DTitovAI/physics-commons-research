# Low-temperature second Griffiths inequality for arbitrary overlap monomials on every finite Heisenberg graph

**Main result.** For each fixed finite weighted graph (also disconnected) the inequality holds at all sufficiently large couplings $K$ along the given positive edge-weight ray. The [uniform extension](uniform.md) gives one threshold for all pairs of monomials, independent of their degree. The present file first proves the fixed-monomial theorem and identifies the order of the first nonzero term on connected graphs. Pairs may be repeated, shared or nonadjacent, and may join distinct interaction components. For connected graphs the covariance is either identically zero or has a strictly positive leading coefficient, with an explicit rule for its order. Sections 1–6 prove the core case. Sections 7–8 treat bridges, cut vertices and disconnected graphs.

## 1. Statement

Let $G=(V,E,w)$ be a finite simple graph with positive edge weights, at least three vertices, remaining connected after deletion of any one vertex. Give unit spins in $\mathbb R^3$ the probability density proportional to
$$
 \exp\left(-K\sum_{ij\in E}w_{ij}(1-s_i\cdot s_j)\right)
$$
against product uniform sphere measure. Put $X_{ij}=s_i\cdot s_j$ for **all** distinct vertices, including nonneighbors.

**Core theorem.** For any two fixed nonempty lists of pairs $F_0,G_0$, with repetitions and common pairs allowed, put $F=\prod_{e\in F_0}X_e$, $G'=\prod_{f\in G_0}X_f$. There are an integer $k\ge0$ and $c>0$ such that
$$
 \operatorname{Cov}(F,G')=c K^{-2-k}+O(K^{-3-k}).                 \tag{1}
$$
The integer is the minimum of the delays of the cross pairs, computed below by finite Laplacian solves and neighborhood expansions. The coefficient is the sum, with multiplicities, of the leading coefficients of the cross pairs attaining that minimum. Empty products or self-pairs cause no difficulty since $X_{ii}=1$.

For [PC-10873](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10873) this gives strict positivity at sufficiently large coupling on each fixed two-vertex-connected induced lattice graph. In particular it applies on rectangular boxes with at least two nontrivial directions. Indeed two-dimensional rectangular grids are unions of square cycles attached along edges, and adding layers in a further direction preserves connectivity after one deletion. At this stage the threshold may depend on the graph and both lists. There is no restriction on the graph obtained by adding the measured pairs. The theorem does not decide the sign at all temperatures.

## 2. The delay calculation

Let $L$ be the weighted Laplacian. For a set $S$ of at least two vertices let $\mathcal B_S$ be the space of zero-sum vectors supported in $S$. The solution of $Lu=a$ is a potential modulo constants. Use $G_*$ for the inverse with one vertex pinned, extended by a zero row and column. Thus $u=G_*a$ solves the full equation for any zero-sum $a$.

For sets $S,T$ of size at least two define $Z_0(S,T)$ by
$$
                   a^T G_* b=0\quad(a\in\mathcal B_S,\ b\in\mathcal B_T).
$$
This says that every potential from $S$ is constant on $T$, and conversely. In this case the sets are disjoint. The potential of a unit dipole has its unique maximum and minimum at its two endpoints. For example, attainment of the maximum away from the source would propagate by harmonicity along a path to the sink avoiding the source, contradicting the sink equation. This uses two-connectivity. It proves disjointness and also implies that, on grounding potentials from $S$ at their common value on $T$, the open support
$$
 U(S,T)=\{i:\ u_i\ne0\text{ for some such grounded potential}\}
$$
contains $S$. Here “open support” just means the displayed vertex set. Let $B(S,T)$ be the vertices outside $U$ adjacent to $U$, and $S^+=U\cup B$. Write $T^+$ for the opposite construction. Set
$$
 Z_{j+1}(S,T)\ \Longleftrightarrow\
 Z_0(S,T)\ \text{ and }\ Z_j(S^+,T).
$$
Stop at the first failed test. Its index $k(S,T)$ is the delay. The iteration terminates because the first set grows strictly at every successful test. For a cross pair use the two endpoint sets. The calculation uses the **original interaction graph**, including its weights, throughout.

We need three facts about these tests.

**(i) Symmetry.** Under $Z_0$, write $U=U(S,T)$ and $D=U(T,S)$. Then $S^+$ passes $Z_0$ against $T$ precisely when $U,D$ are disjoint and have no connecting edge. Indeed the opposite potentials are already grounded on $S\subset S^+$, so they must vanish on all of $S^+$. The condition is symmetric and is exactly $Z_1$. In this case growing one set leaves the other side's first expansion unchanged, since the grounding values do not change. By induction all $Z_j$ are symmetric. More explicitly for $j\ge2$, using symmetry at smaller indices to expand $T$ second gives $Z_1(S,T)$ together with $Z_{j-2}(S^+,T^+)$.

**(ii) Reduction to the boundary.** Under $Z_1$ the set $B=B(S,T)$ has at least two vertices, since a singleton would separate $U$ from $T$. For all $j$,
$$
                          Z_j(B,T)\iff Z_j(S^+,T).               \tag{2}
$$
Grow the second set only, using (i). It starts outside $U\cup B$. As long as it remains there, its potentials constant on $B$ have that same value on $U$ by the Dirichlet problem on each component. Hence the tests agree and give identical next expansions. The next expansion cannot enter $U$, since all its neighbors outside it belong to $B$, where the grounded potentials vanish. If it touches $B$, both tests fail by disjointness. This proves (2).

**(iii) Stability under adding measured edges.** First, $Z_j(S,T)$ persists on adding any nonnegative weight to an edge within $S$. Grow $T$ only. Whenever the test passes, potentials from the current second set are constant on $S$. They still solve the equations after the addition, and the added edge between two grounded vertices cannot change the expansion. This proves the assertion also for additions within $T$ by symmetry.

More generally, if $Z_j(S,T)$ and $Z_j(S,H)$ both hold, adding a nonnegative edge within $H$ preserves $Z_j(S,T)$. At index zero, potentials from $S$ are unchanged since they are constant on $H$. For the induction step, the expansion $S^+$ toward $T$ is unchanged by the addition, since the edge endpoints are both in $U(S,T)$ or both outside it. If some potential from $S$ has different constant values on $T$ and $H$, then $H\subset U(S,T)$ and the preceding within-set argument applies to $Z_{j-1}(S^+,T)$. Otherwise the expansions toward $H$ and $T$ coincide. Use induction with $S^+$ in place of $S$.

In particular if every cross pair from two lists passes $Z_j$, they all keep passing after arbitrary nonnegative increments on any of the listed pairs. Apply the preceding result one addition at a time, taking the source from the opposite list. This stability is needed for products.

## 3. Local asymptotic calculus

Write $t=1/K$. Pin one spin to the north pole by rotation invariance. Near alignment use $s_i=(\sqrt t\,x_i,\sqrt{1-t|x_i|^2})$, $x_i\in\mathbb R^2$, $x_{\rm pin}=0$. The leading density is Gaussian with two independent components of covariance $G_*$. The first relative correction before normalization is $tV_1$, where, writing $\delta h=h_i-h_j$ on a summed edge,
$$
 V_1=\tfrac12\sum_i |x_i|^2-\tfrac18\sum_{ij}w_{ij}(\delta |x|^2)^2.     \tag{3}
$$
The first term is the area Jacobian. The same formula applies when only an interior vertex set is integrated with fixed near-aligned boundary spins. Sum the first term over interior sites and include the edges incident to the interior in the second. Terms depending on the boundary alone cancel after normalization.

Here are details on the use of expansions below. With the single spin pinned, alignment is the unique minimizing configuration and the Hessian is positive. With a nonempty fixed boundary meeting every interior component the same holds when the boundary spins agree. For nearby boundary data the unique nearby minimizer depends smoothly on those data by the invertible Dirichlet Hessian, and a compactness gap excludes all other competing minima. Finite-order Laplace expansions therefore hold uniformly with any fixed number of derivatives in nearby edge weights or boundary data. This also permits small signed weights on additional pairs near zero, as the original positive Hessian and compactness gap persist. One direct justification is to center at the smooth minimum, extract the common exponential, use a smooth local change to quadratic coordinates and expand the amplitude against the fixed Gaussian. Outside the chart all terms including a fixed number of derivatives are exponentially small. The same operation on numerator and denominator gives expansions for conditional averages. Iterated conditional observables here are bounded on the whole space and have such smooth expansions near alignment. To iterate, discard the exponentially small contribution of interior configurations outside the previous alignment chart. Derivatives of the conditional integrals away from alignment grow at most polynomially in $1/t$ by differentiating bounded observables and normalized Boltzmann factors a finite number of times.

After scaling the boundary coordinates by $\sqrt t$ the coefficients are polynomials in the tangent variables. A common half-turn around the polar axis excludes odd powers of $\sqrt t$. At each fixed required order these computations may also be made directly using (3) with the leading conditional Gaussian. For example restrict the scaled exterior and interior variables in the aligned chart to growing logarithmic balls, taking the interior ball large enough to contain the harmonic means. The tails after centering are smaller than any power, and Taylor remainders are bounded by higher powers times polynomial factors. Expanding one order further absorbs logarithmic losses. The identities obtained for each fixed scaled boundary apply to the polynomial coefficients of the smooth expansions.

Call a bounded rotation-invariant observable on $S$ admissible of order $p$ if it has these local smooth expansions and, up to a scalar depending on $t$, begins with
$$
          t^p q(x),\qquad q(x)=\tfrac12\sum_a\left|\sum_i a_i x_i\right|^2,
          \quad \operatorname{span}\{a\}=\mathcal B_S.               \tag{4}
$$
The sum uses a fixed finite family, with positive coefficients absorbed by scaling. The defect $1-X_{ij}$ is admissible of order one on $\{i,j\}$. Also set $D_a=\tfrac12|\sum_i a_i s_i|^2$. Then
$$
 D_a=t\,|\sum_i a_i x_i|^2/2+t^2(\sum_i a_i|x_i|^2)^2/8+O(t^3).
$$
Subtract $t^{p-1}\sum_a D_a$ from (4)'s observable, including its full higher terms in the subtraction. The remaining first possible nonscalar coefficient at order $p+1$ is a polynomial in **differences** inside $S$. Indeed rotate all spins of $S$ by a small common rotation whose leading action is $x_i\mapsto x_i+c+O(t)$ for arbitrary fixed $c$. Invariance and absence of lower nonscalar terms force that coefficient to be translation invariant.

## 4. First two possible orders

For ordinary single-pair probes these two orders, including the balanced formula (7), are already given by [Bo Chen, Sections 3 and 5](https://github.com/bochencs/frontier-p64-on-griffiths2/blob/f8272110b30bd4b579c2c8b46c9aa0ce20e94dfc/Proof.md). We need the computation for the more general conditional probes in (4). The recursive step addresses the cases where both orders vanish.

For two admissible observables of orders $p,q$ on $S,T$, with source families $a,b$, the coefficient at $t^{p+q}$ of the covariance is
$$
                           \sum_{a,b}(a^T G_* b)^2.               \tag{5}
$$
This follows by Gaussian contraction in two components. If $Z_0$ holds, differences within the two sets are independent in the Gaussian. By the subtraction argument above the coefficient at $t^{p+q+1}$ can then be computed just from the $D_a,D_b$.

For clarity use the partition function with energy $\sum w_{ij}(1-X_{ij})$. Changing $L$ to $L+saa^T+rbb^T$ adds $s D_a+r D_b$, since the added pair weights for $a$ are $-s a_i a_j$ at $i<j$. The covariance of the two defects is $t^2\partial_s\partial_r\log Z$ at zero. With $d_i=(G_*)_{ii}$ and $R_{ij}=d_i+d_j-2(G_*)_{ij}$, the coefficient of $t$ in $\log Z$ is
$$
             A_1=\mathbb E V_1=\tfrac14\left(\sum w_{ij}R_{ij}^2-d^TLd\right).   \tag{6}
$$
Indeed for two tangent coordinates $\mathbb E(|x_i|^2 |x_j|^2)=4d_i d_j+4(G_*)_{ij}^2$, giving $\mathbb E(\delta|x|^2)^2=8(d_i-d_j)^2+8(d_i d_j-(G_*)_{ij}^2)$. Substitute $4(d_i d_j-(G_*)_{ij}^2)=2R_{ij}(d_i+d_j)-R_{ij}^2-(d_i-d_j)^2$ and $\sum_j w_{ij}R_{ij}=2-(Ld)_i$ off the pin.

Under $Z_0$ put $u=G_*a,v=G_*b$ initially. The first variations of $G_*$ are $-uu^T,-vv^T$ and the mixed variation vanishes. Explicit weight variations paired with the opposite potential contribute zero because that potential is constant on the support of each added edge. Thus the contribution of $a,b$ at the next order is
$$
 \partial_s\partial_r A_1
 =\tfrac12\left[\sum w_{ij}(\delta u)^2(\delta v)^2
                         -\sum w_{ij}\delta(u^2)\delta(v^2)\right].
$$
The second pairing is unchanged by shifting either potential by a constant, since $a^T(v^2)=b^T(u^2)=a^T v=0$. Ground $u$ on $T$ and $v$ on $S$. Use $(L u^2)_i=2u_i a_i-\sum_j w_{ij}(u_i-u_j)^2$. The resulting coefficient is
$$
                 \tfrac12\sum w_{ij}(\delta u)^2
                    \left[(\delta v)^2+v_i^2+v_j^2\right].         \tag{7}
$$
It is nonnegative. If the sum over all $a,b$ vanishes, at every edge where some $u$ varies all $v$ vanish at both ends. The symmetric statement follows from the preceding symmetric expression. A vertex where some $u$ and some $v$ are both nonzero would propagate those same two nonzero values along every incident edge, hence throughout the graph, an impossibility. Adjacent nonzero supports are then excluded by (7). The converse is immediate. Thus the sum vanishes exactly under $Z_1$.

## 5. Elimination of a delayed interaction

Suppose $Z_1$ holds. Integrate all spins of $U=U(S,T)$ conditional on the remaining spins. This leaves the covariance unchanged if the first observable is replaced by its conditional mean, since the second observable is supported outside $U$. We keep the original physical law for subsequent calculations. The conditional mean is supported on $B=B(S,T)$.

**Claim.** This mean is admissible of order $p+1$ on $B$. For fixed scaled boundary data let $H$ be their harmonic extension into $U$. The leading conditional Gaussian is $H+\xi$, with $\xi$ zero on $B$ and covariance the Dirichlet inverse in each component. Every grounded $u$ from (4) is supported in $U$ and solves $Lu=a$ also at the boundary with zero right side there. Hence $a^T H=0$ by summation by parts. Thus $H$ takes a single value $h$ on $S$. The conditional average of the leading term is constant. The remainder polynomial in differences from Section 3 also has constant leading conditional average. It remains to evaluate the next coefficient for $D_a$.

Put $R=a^Tu$ and let the edges below be incident to $U$. The direct quartic term in $D_a$ gives the boundary-dependent part $R|h|^2/2$. Its covariance correction from (3) is obtained by twice differentiating $V_1$ along $u$ in each component, summing, and multiplying by $1/2$, by Gaussian integration by parts. The boundary-dependent part of the result is
$$
 -\tfrac12\sum w_{ij}|\delta(uH)|^2
 -\tfrac12\sum w_{ij}\delta(u^2)\delta(|H|^2).
$$
Indeed only terms quadratic in $H$ survive after the two derivatives and the centered Gaussian average, apart from constants. To combine these terms use
$$
 \sum w_{ij}|\delta(uH)|^2
   =\sum w_{ij}u_i u_j|\delta H|^2+R|h|^2,\qquad
 (L|H|^2)_i=-\sum_j w_{ij}|H_i-H_j|^2\quad(i\in U).
$$
The first identity follows by expanding the squares and using $Lu=a$. The final leading boundary form, summed over the family in (4), is
$$
             \tfrac12\sum_a\sum w_{ij}
                   (u_i^2+u_j^2-u_i u_j)\,|\delta H|^2.            \tag{8}
$$
Every edge incident to $U$ receives a strictly positive total coefficient. The graph of those edges on $U\cup B$ is connected. To see this, any two distinct components of $U$ can be tested with a dipole between vertices of $S$ in the two components. Each component contains a vertex of $S$ by uniqueness for the zero Dirichlet problem. For that dipole the two components carry respectively strictly positive and strictly negative potentials by the Dirichlet maximum principle, and all other components carry zero. At each boundary vertex the net flux is zero. Therefore every boundary neighbor of one component is a boundary neighbor of the other. This proves connectivity, including trivially the case of one component.

It follows that (8) vanishes only on constant boundary values. The harmonic extension is linear and acts componentwise, so the form has representation (4) with sources spanning $\mathcal B_B$. This proves the claim.

Now induct on the delay. Equations (5) and (7) handle delays zero and one. For delay at least two the claim increases $p$ by one and (2) decreases the delay by one. The covariance of any two admissible observables thus has a strictly positive leading coefficient at order $p+q+k(S,T)$. In particular this proves the single-pair case of (1) since covariance is unchanged on replacing both overlaps by their defects.

## 6. From pairs to arbitrary monomials

Take the minimum $k$ of the cross-pair delays. Let $H(t,w)=\log Z$ and omit its weight-independent terms. It has an expansion in nonnegative integer powers of $t$, smooth to any required finite derivative order as in Section 3. For each coefficient of degree below $k$, its mixed derivative with respect to **any** one edge in each list vanishes, by the single-pair result and the factor $t^2$ in the covariance identity. By stability in Section 2 this vanishing holds on the whole orthant of nonnegative additions on listed edges. Taking further derivatives, using one-sided derivatives at zero, proves the same vanishing for **every mixed list** containing both colors. In the case $k=0$ this vanishing requirement is empty.

Introduce a distinct source variable for each occurrence in the lists and take the joint cumulant of its $X_e$. For any sublist of size $m\ge2$ this is $t^m$ times the corresponding derivative of $H$, since the energy uses $1-X_e$ and the linear terms in the logarithm drop out. Every mixed cumulant is therefore $O(t^{m+k})$. Expand the joint moment by set partitions and subtract the product of the two moments. Exactly the partitions with a mixed block survive. The sole contributions at order $t^{2+k}$ come from one mixed pair of minimum delay with every other occurrence a singleton. Singletons tend to one, and nonsingleton pure blocks vanish. This proves (1) with the asserted positive coefficient.

## 7. Extension to every connected interaction graph

We now prove a stronger version. On **every finite connected graph** a pair of nonconstant monomials has either identically zero covariance or a strictly positive leading term of the form (1). The latter holds exactly when some measured pair from each list traverses a common interaction block.

Use the usual block decomposition into maximal two-vertex-connected pieces, counting each bridge as a block. The incidence tree has nodes for blocks and original vertices, joined by membership, including nonarticulation vertices as leaves. This description follows also by successively splitting at a cut vertex, duplicating it in each child and gluing the child trees back at that vertex node. The path of a measured pair in this tree specifies a list of blocks and an entry and exit vertex for each. For a block $C$, write $\pi_C$ for projection of each vertex to its attachment in $C$, fixing vertices in $C$. A pair traverses $C$ precisely when its two projections differ.

**Zero tests.** Use the recursion in Section 2 on the connected graph, allowing a delay of infinity if every test succeeds. The parts of Section 2 needed for stability, namely (i) and (iii), still hold. To check this, replace $S\subset U$ by $S\subset U\cup B=S^+$. For each vertex of $S$ some source there is nonzero, and the Laplacian equation then requires a nonzero potential there or at a neighbor. Thus the expansion contains $S$, even if the expansion is no longer strict. In (i) the opposite potentials have already been grounded on $S$, so the same disjointness and nonadjacency test applies to the two **potential supports**. In (iii) the proofs only use constancy, the invariance of the expansion under the indicated additions, and symmetry. Neither strict growth nor disjointness of the two terminal sets is used. If $Z_0$ holds, the first test against the expanded set can always be formed since it contains the old set. We do not use (ii) on this larger graph.

We establish the correspondence between the zero tests and actual single-pair covariances.

* When there is no common block, a vertex $z$ separates the two paths. In detail, the paths can meet only in a vertex node, in which case use that vertex. For disjoint paths take a separating vertex node on their connecting path, possibly its endpoint. Group the incident components into two sides sharing only $z$, with one measured pair on each side including possibly $z$. A source from the first side produces a potential constant throughout the other side. After grounding, the expansion remains in the first side including $z$. This repeats indefinitely. The overlaps are independent by conditioning on $s_z$, since both conditional laws of the overlaps are rotation invariant and independent of the direction of $s_z$.
* Transfer $a^TG_*b$ for two unit dipoles equals the sum of the transfers between the projected dipoles in their common blocks. In fact on any block the potential solves the block equation with the projected sources, by summing the full Laplacian equations over each attachment fiber. Telescope the potential differences along the second path. If the paths have at least two blocks in common, orient them along their common segment. In each common block there is then at least one common entry or common exit with the same orientation. Each transfer is strictly positive by the unique extrema property in that block, immediate also on a bridge. The delay is zero, and (5) applies on any connected graph by the pinned Gaussian calculation.
* Suppose there is exactly one common block $C$. If the transfer is nonzero use the same Gaussian argument. Otherwise $C$ is a non-bridge block, and the projected pairs are disjoint by Section 2. Conditional on its spins, the four exterior attachments of the original endpoints are independent, with any endpoint on $C$ already fixed. Each conditional mean of an endpoint spin is a scalar multiple of the spin at its attachment, by rotation symmetry. Each scalar tends to one with error $O(t)$ by the pinned expansion. The marginal on $C$ is its unmodified Gibbs law, since each attached partition function is constant. Thus the covariance is the covariance of the projected overlaps on $C$ times the product of the four scalars.

In the last case the recursive delay on the full graph equals the delay on $C$. Here are details to ensure that a zero in the full recursion is tested with the right grounding. Write $c,d$ for the two projections of the second pair. Initially the growing first set avoids both fibers over $c,d$. As long as it avoids their interiors (the fibers minus their base vertices), its transfer test against the second pair is exactly the test of its projection against $\{c,d\}$. Indeed all its sources project onto the entire zero-sum source space on its projection, the potential on $C$ solves that projected equation, and the two target fibers have constant potentials. Whenever the test passes, the projection avoids $c,d$ themselves by the two-connected result on $C$. The grounded support in the full graph then projects to exactly the grounded support on $C$. Each vertex in the latter support occurs on the core itself. Any extra variation away from the core is in fibers over the projected first set, already in the core support by the unique extrema property. The closed neighborhood therefore projects to the next expansion on $C$. It can reach the target fibers only at their base vertices, since they were entirely grounded. This proves the assertion by induction up to and including the first failed test.

This proves the finite-delay statement for pairs and identifies infinite delay with disjoint block lists. For products of finite minimum delay the argument of Section 6 now applies verbatim with the extended stability result, including on graphs whose blocks change under increments. If every cross delay is infinite the two products are independent. To see this jointly, root the incidence tree at a vertex, draw its spin uniformly and independently sample each block with its parent spin pinned north. Rotate the block to match the already sampled parent spin, using a fixed measurable choice of rotation for each direction. This gives the Gibbs law by successive conditional sampling. Use relative frames, composing the child rotations with the frame inherited from its parent. Every overlap depends only on the independent block samples on its path. The ancestral frame cancels from the dot product, including when the paths to the two endpoints first separate inside a block. Disjoint sets of blocks for the two lists imply independence. This completes the connected case. A single vertex has only constant observables.

## 8. Disconnected graphs and pairs between components

**Fixed-monomial conclusion.** For every fixed finite graph with positive interaction weights on its edges, including disconnected graphs, and any two fixed overlap monomials, the second Griffiths inequality holds for all sufficiently large $K$. Thus in the question the entire finite-volume, fixed-observable low-temperature regime is covered. This statement allows the threshold to depend on the data.

Make a multigraph whose vertices are the connected interaction components. Record measured pairs between them as edges of two colors according to their list. Keep the incidences of pairs internal to a component as loops when accounting for dependence. Loops count twice in degrees. At infinite coupling there is one independent uniform unit spin per component. Convergence of expectations follows by concentration at alignment in each connected component and boundedness.

If the total degree is odd at some vertex, spin inversion of that component makes both terms of the covariance zero. If every total degree is even but a color has odd degree somewhere, the product of separate means vanishes. The joint mean is nonnegative at every coupling by expansion of the Boltzmann factors into nonnegative powers of overlaps and the even moments of the sphere. In this expansion every monomial integral is nonnegative by component-coordinate expansion and individual coordinate reflections.

Suppose both colors have even degrees everywhere. If there is a simple cycle using both colors (including a cycle of two parallel edges), the limiting covariance at infinite coupling is **strictly positive**. We give the strictness argument using the method of [Herbst, Section 2](https://arxiv.org/abs/2209.11850). On independent spins let $P_h$ be the heat flow of the sum of the sphere Laplacians. It preserves nonnegative linear combinations of overlap monomials. Indeed on the $m$ incident factors at a vertex with direction $z$ and opposite spins $w_i$, the Laplacian gives the diagonal term $-m(m+1)$ times the product plus a sum over unordered pairs $i,j$ with coefficient two replacing those factors by $w_i\cdot w_j$. Drop identity loops. Exponentiation in the finite formal list of monomials of at most the original degree preserves the cone, by shifting the diagonal before taking the exponential series.

For monomials $f,g$, the derivative of $\mathbb E[fP_h g]$ is minus the sum of the mean gradient pairings. Each pairing of differentiated edges at the same vertex is nonnegative after integration. Fix its spin by rotation to the first coordinate vector. The two opposite spins enter via their dot product in coordinates two and three only. Expand all remaining factors into coordinates and use even moments. At $h=0$, choose two consecutive differently colored edges at a color change of the mixed cycle. Put coordinate two along the rest of that cycle and on the two opposite ends in the gradient pairing. Put coordinate one on all other edges. The total even degrees ensure a strictly positive integral of this term. Thus the derivative is strictly negative initially and never positive. Heat flow tends to the mean on the compact product of spheres, proving strictness. By convergence the covariance is positive at large $K$.

Finally suppose there is no mixed cycle. Split any component $C$ incident to both colors into two independent identical copies, attaching its first-color endpoints to one copy and its second-color endpoints to the other. This cannot increase the joint mean at sufficiently large $K$. To see this, every connected part of the multigraph with the vertex $C$ removed has edges back to $C$ of at most one color. Two different colors back to $C$ would close a mixed simple cycle. Condition on the spins of $C$ and integrate all other components. The joint expectation has the form
$$
                  \text{const}\ \mathbb E_C[A(s_C) B(s_C)].
$$
The constant comes from unattached parts and is nonnegative. The two factors group the attached parts by their color **at** $C$, including internal loops of that color. Each part may have both colors farther away. After splitting, the same expression has $\mathbb E_C A\,\mathbb E_C B$ in place of the joint expectation.

Both $A$ and $B$ are nonnegative linear combinations of finitely many overlap monomials on $C$. Expand the exponentials of the integrated components and integrate spins there one at a time. Each even spherical moment is a positive multiple of the sum of all Kronecker pairings, obtained by separating the radius of a standard Gaussian. Each contraction therefore leaves products of overlaps on the remaining spins with nonnegative coefficients. For each fixed $K$ the expansion is absolutely convergent, also seen by setting all remaining spins equal to bound the coefficient sum. The number of unintegrated endpoints is bounded by the original measured incidences at $C$, independently of $K$. The connected result of Section 7 thus gives a common threshold for all monomial pairs here, regardless of the dependence of their coefficients on $K$.

Splitting preserves each single-color expectation and cannot create a mixed cycle. In fact a cycle after splitting would map to an edge-distinct closed walk before splitting. It cannot visit both new copies since that would require an outside path between different colors back to $C$. It would therefore have been a cycle already. After finitely many splits the colors have independent interaction components and their joint mean is the product of the two original means. Taking the maximum of the finitely many thresholds proves the claim.

See the [examples and checks](tests.md) for a family with delay two, tests at articulations and checks of the component argument.
