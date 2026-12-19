# A low-temperature sign theorem for all connected rotor networks on at most eight sites

## Claim and scope

Let $H$ be a fixed connected finite undirected graph on two through eight vertices, with strictly positive edge weights $J$. An absent edge has weight zero. Take $O(n)$ unit spins with $n\ge3$ and the usual uniform reference distribution. Give the system density proportional to $\exp(\beta\sum_e J_e X_e)$, where $X_{ij}=\sigma_i\cdot\sigma_j$. A probe is any pair of distinct vertices, whether or not joined by an edge.

**Theorem 2.** For any fixed two polynomials in the probe overlaps with nonnegative coefficients, the covariance is nonnegative for all sufficiently large $\beta$. For two monomials it vanishes identically if their probes traverse disjoint sets of blocks of $H$. Otherwise it is asymptotic to $C\beta^{-r}$ with $C>0$ and $r\in\{2,3,4,5\}$. Each order occurs, already for two single probes.

A block means a maximal two-vertex-connected subgraph, with a bridge taken as a two-vertex block. A probe traverses the blocks along the unique block path between its ends, ignoring blocks incident just at an end with no travel inside them. The theorem has no uniform threshold as a conclusion. The benchmark imposes a cap on the sum of the actual couplings $\beta J_e$. An asymptotic along a ray need not reach its sign regime inside that cap. The separate finite-interaction theorem in [finite.md](finite.md) works inside the cap.

## 1. Pinned expansion

Write $q=\beta^{-1}$, $d=n-1$. Use the same symbol $a$ for a probe and its oriented contrast vector $e_i-e_j$ when unambiguous. The orientation of each edge is arbitrary. Put $L=\sum_e J_e ee^t$, ground one vertex, and extend the grounded inverse $G$ by a zero row and column. All determinants of $L$ below are grounded. Set
$$
 T_{ab}=a^tGb,\qquad R_a=T_{aa},\qquad D_i=G_{ii}.
$$
Voltages can equivalently be obtained by solving the ungrounded equation up to an additive constant. Denote differentiation in the coupling of a probe by $\partial_a$, also for a missing edge. For $l$ occurrences, including repetitions, the joint cumulant of the $X$'s is $q^l$ times the corresponding derivative of $\log Z$.

Pin the root spin at the pole by rotation invariance. The unique maximum is the aligned state. At each other site use the chart
$\sigma_i=(\sqrt q\, y_i,\sqrt{1-q|y_i|^2})$, and $y_{\rm root}=0$. Up to a term $C(q)$ independent of the weights,
$$
 \log Z=q^{-1}\sum_e J_e+C(q)-\frac d2\log\det L+
 q c_1+q^2 c_2+q^3 c_3+O(q^4).
$$
The series can be continued and differentiated to any fixed finite order near these weights. Here and below a neighborhood can include small signed changes at missing edges. To justify this, the exact energy loss from alignment is $\frac12\sum J_e|\sigma_i-\sigma_j|^2$. The grounded quadratic form stays positive definite in that neighborhood. Outside a fixed small cap one has a uniform exponential gap. In the cap the transverse variables have an integrable Gaussian majorant times a constant from the area elements. One can first restrict $|y|\le K\sqrt{\log(1/q)}$, taking $K$ large for the desired precision. Taylor expansion there, carried one order further than needed, absorbs any fixed powers of the logarithm. Differentiating the integral after removing the aligned exponential only inserts factors $(X_a-1)/q$, bounded by a quadratic in the cap and by $2/q$ outside. This proves the differentiated expansion by Gaussian integration and division by a leading coefficient bounded away from zero.

Write $\Delta_e u=u_i-u_j$. The leading Gaussian has $d$ independent fields with covariance $G$. The first log coefficient is the Gaussian expectation of
$$
 \tfrac12\sum_i |y_i|^2-\tfrac18\sum_e J_e(\Delta_e |y|^2)^2.
$$
The two terms come respectively from the area density and the squared difference of the last coordinates. The Gaussian fourth moment for edge $ij$ in the second term is
$2d(D_i^2+D_j^2-2G_{ij}^2)+d^2(D_i-D_j)^2$.
Using $\sum_j J_{ij} R_{ij}=2-(LD)_i$ away from the root, hence
$\sum_{ij\in E}J_{ij}(D_i+D_j) R_{ij}=2\sum_i D_i-\sum_e J_e(\Delta_e D)^2$
with each edge counted once, gives
$$
 c_1=\frac d8\sum_e J_e\{R_e^2-(d-1)(\Delta_e D)^2\}. \tag{1}
$$

## 2. When the Gaussian covariance vanishes

The determinant term gives the pair covariance at order $q^2$ with coefficient $dT_{ab}^2/2$. Suppose $T_{ab}=0$. Shift the voltages $v=Ga$ and $w=Gb$ separately to vanish on the two ends of $b$ and of $a$, respectively. In grounded coordinates
$\partial_a G=-(Ga)(Ga)^t$ and $\partial_a\partial_b G=0$ at zero transfer. The explicit weight derivatives in (1) vanish since the opposite voltage has zero difference across the marked edge. The mixed derivative is
$$
 \partial_a\partial_b c_1=\frac d4\sum_e J_e
 \{(\Delta_e v)^2(\Delta_e w)^2-(d-1)\Delta_e(v^2)\Delta_e(w^2)\}.
$$
Shifting the voltages in this sum is legitimate since the cross terms vanish by $a^t w^2=b^t v^2=T_{ab}=0$, where powers of site functions are pointwise. Now
$\sum J_e\Delta_e v\,\Delta_e(vw^2)=a^t(vw^2)=0$.
Expanding this identity yields
$$
 \partial_a\partial_b c_1=\frac d4\sum_{ij\in E} J_{ij}(\Delta_{ij}v)^2
 \{(\Delta_{ij}w)^2+(d-1)(w_i^2+w_j^2)\}. \tag{2}
$$
The exchanged formula also holds. If this is zero, every edge touching the nonzero set of one voltage has zero drop in the other. The sets $U=\{v\ne0\}$ and $V=\{w\ne0\}$ are disjoint, since from a common site both nonzero values would propagate unchanged over the connected graph. No edge joins them.

## 3. Eliminating the two supports

First assume $H$ is two-vertex-connected, with at least three vertices. A dipole voltage attains its maximum and minimum uniquely at the two injecting sites. Indeed any other maximizer is harmonic and forces equal values along a path to the minimizing site avoiding the maximizing source, a contradiction. This also handles minima. In particular probes sharing an endpoint have nonzero transfer. In the zero case of (2) the ends of $a$ are in $U$ with opposite signs, and likewise for $b$ in $V$. Each sign domain of $v$ is connected, since a component without the required source contradicts the maximum principle. The exterior neighbors $A$ of $U$ and $B$ of $V$ lie in $Z_0=H\setminus (U\cup V)$. Every member of $A$ touches both signs by harmonicity, and $|A|\ge2$ by two-connectivity. The same holds for $B$.

Condition on the spins in $Z_0$ and pin the root there. The interiors are conditionally independent. We compute the first nonconstant term of $F_a=\mathbb E[X_a\mid\sigma_{Z_0}]$. Let $z$ be the exterior transverse coordinates, $m$ their harmonic extension into $U$, and $H_U$ the inverse of the Dirichlet matrix on $U$, extended by zero to its exterior. In sums below include precisely edges touching $U$. We have $H_U a=v$ there, $\Delta_a m=0$ and $\partial_a m=0$. Indeed $a^tm=v^t Lm=0$ using the global equation $Lv=a$ and harmonicity on $U$. Differentiation of the Dirichlet equation then gives the second assertion about $m$.

The conditional leading Gaussian is $m+\xi$, with $d$ independent fluctuation fields of covariance $H_U$. The conditional mean is $q\,\partial_a$ of the conditional log integral. The order-$q$ coefficient of the mean is $-dR_a/2$, independent of $z$. For its order-$q^2$ coefficient differentiate the first log correction in Section 1, with the area sum over $U$ and the Gaussian just described. The quartic in $m$ has zero derivative. The area term contributes only a constant. To see the quadratic term explicitly, the part quadratic in $m$ of $\mathbb E(\Delta_{ij}|m+\xi|^2)^2$ is
$$
 2d\Delta_{ij}|m|^2\,\Delta_{ij}\mathrm{diag}(H_U)
 +4\,\mathbb E(m_i\cdot\xi_i-m_j\cdot\xi_j)^2 .
$$
Using $\partial_a H_U=-vv^t$ and the explicit derivative of the marked coupling gives, with $m_*$ the common value at the ends of $a$,
$$
 -\tfrac12 R_a |m_*|^2
 +\tfrac d4\sum J_e\Delta_e|m|^2\Delta_e(v^2)
 +\tfrac12\sum J_e|\Delta_e(vm)|^2 .
$$
The middle sum without its prefactor equals $-\sum J_{ij}|\Delta_{ij}m|^2(v_i^2+v_j^2)$ by harmonicity tested against $v^2m$. The last sum without its prefactor equals $R_a|m_*|^2+\sum J_{ij}v_iv_j|\Delta_{ij}m|^2$ by testing $Lv=a$ against $v|m|^2$. Consequently
$$
 F_a=C_a(q)-q^2 Q_a(z)+O_{L^2}(q^3),\qquad
 Q_a(z)=\tfrac14\sum_{ij}J_{ij}
 [d(v_i^2+v_j^2)-2v_i v_j]\,|m_i-m_j|^2 . \tag{3}
$$
Here $C_a$ is deterministic. All coefficients on the indicated edges are strictly positive for $d\ge2$. Thus the scalar-coordinate form on $A$ has kernel exactly the constants, since the graph of the incident edges is connected through the two sign domains and their boundary.

For precision about the conditional error, for exterior coordinates of size at most $K\sqrt{\log(1/q)}$ the conditional integral is bounded below, after removing the aligned exponential and chart scales, by a positive constant times $\exp(-C(1+|z|^2))$, by integrating in a unit ball around the harmonic lift. Configurations outside the chart cost a fixed gap, as every interior site has a path to the boundary. Inside, use the Dirichlet Gaussian tail centered at the lift for the transverse energy and bound the additional last-coordinate loss by nonnegativity. The polynomial loss in $q^{-1}$ from the lower bound is absorbed by increasing the interior logarithmic cutoff. Termwise Gaussian integration produces polynomials in $z$ times the common leading integral. Division cancels that integral. Keeping one extra Taylor order controls the remainder even after powers of the logarithm. The unconditional Gaussian tail from Section 1 handles exceptional exterior spins since the true conditional mean is bounded and the chart variables can be set to zero outside the cap. This gives expansions through $q^3$ with polynomial coefficients and $o_{L^2}(q^3)$ error, and convergence of all fixed rescaled overlap moments.

## 4. The last two orders

Regard $Q_a,Q_b$ also as their scalar matrices on the full vertex set, extended by zero. Conditional independence, (3) and Gaussian fourth moments give at order $q^4$ the coefficient
$$
 2d\,\mathrm{tr}(Q_a G Q_b G).
$$
It is the squared Frobenius norm of $Q_a^{1/2}GQ_b^{1/2}$ times $2d$. It vanishes exactly if every contrast in $A$ has zero transfer to every contrast in $B$, since the ranges are the full spaces of contrasts there. Common boundary vertices are impossible in this case by the strict maximum principle above.

Now $U,V,A,B$ are disjoint sets of size at least two. The site bound forces exactly two of each and exhausts all sites. The only connections between $U\cup A$ and $V\cup B$ run from $A$ to $B$. Write $c,f$ for the two boundary contrasts. Then $T_{cf}=0$. Formula (2) gives $C_{cf}=\partial_c\partial_f c_1>0$ because on any connecting edge the $c$ voltage drops strictly from its extremum and the $f$ voltage is nonzero at its own end.

Each conditional mean now depends only on its own boundary overlap by rotation invariance. Write $Q_a=k_a|z_{c_1}-z_{c_2}|^2$ with $k_a>0$, and similarly $k_b$. Rotate the first boundary spin to the pole for each conditional integral separately. The squared transverse coordinate of the second is $2r_c-q r_c^2$ with $r_c=(1-X_c)/q$. Rotation invariance makes each polynomial coefficient a polynomial in this squared length. Thus
$$
 F_a=C'_a(q)+2 k_a q(X_c-1)+q^3 P_a(r_c)+o_{L^2}(q^3)
$$
for a fixed polynomial, and similarly for $b,f$. The limiting $r_c,r_f$ are independent squared Gaussian lengths divided by two because $T_{cf}=0$. Polynomial moments converge by Section 3. The two mixed linear-polynomial covariances are therefore $o(q^5)$. The linear-linear term gives the strictly positive leading coefficient $4k_a k_b C_{cf}$ at order $q^5$.

## 5. Blocks

At a cut vertex the incident components are independent conditional on the spin there. Every rotation-invariant quantity confined to one branch has a conditional law independent of that spin. Equivalently generate a rooted configuration by sampling independent pinned block configurations and orienting each new block by a fixed measurable rotation taking its pinned spin to the attaching spin. Any dot product internal to a connected union of blocks is invariant under the common orientation imposed at entry. In particular, disjoint connected block subtrees meeting in at most a cut vertex give independent internal overlaps. For arbitrary disjoint collections of used blocks one may also peel a leaf of the minimal block tree joining the collections, integrating its entire terminal monochromatic subtree conditional on its single entry vertex. Its invariant joint law is independent of the entry orientation, so peeling proves independence for the two collections.

For two individual probes with one block in common, integrate the separate exterior tails. A single tail endpoint has conditional mean equal to the attaching spin times the expected overlap along the tail, by rotation invariance. The distinct tails outside the shared block are conditionally independent since otherwise another block would be shared. The covariance is the covariance of the two internal segments times the product of the tail factors. These factors tend to one. A bridge used twice has positive order-two variance. If the paths share more than one block, orient along the shared path. Electrical transfer adds over the common blocks, since the unit flow traverses each block between its terminals and is zero off its path, by the grounded voltage equations. In the first and last shared block the two internal probes have a common end of the same polarity. In every intermediate block they coincide. The transfer contributions are all strictly positive by the same extremum argument, or directly on a bridge. Thus the leading order is two. This proves the single-pair classification on every connected graph in the statement. Order five requires a block of eight vertices, hence the whole graph.

## 6. Products

Consider all occurrences in the two monomials, called left and right. If no pair shares a block, independence was proved above. Otherwise let $r$ be the smallest finite order among all cross pairs. We show every mixed cumulant of length $l\ge3$ is $o(q^r)$. The moment-cumulant expansion of the covariance then leaves at leading order exactly the sum of the positive leading coefficients of order-$r$ cross pairs. Indeed pure singleton means tend to one, all higher cumulants vanish in the limit, and every surviving partition must contain a mixed block.

For $r=2$ the claim follows from Section 1. For $r\ge3$ every cross transfer is zero and remains zero when any marked weights are varied slightly. The rank-one inverse update changes $T_{ab}$ by a multiple of $T_{ah}T_{hb}$ when varying a marked $h$. One factor is a cross transfer. Iterating proves the assertion for simultaneous perturbations. All mixed derivatives of the determinant term therefore vanish.

For $r\ge4$ we need the third derivatives of $c_1$ to vanish. In (2) vary a left weight $h$, so $w$ remains fixed because $T_{hb}=0$. Use the exchanged form of (2) with $(\Delta w)^2$ in front. The explicit weight increment contributes zero. On every old edge with $\Delta w\ne0$ the old $v$ vanishes at both ends, so those summands have zero first derivative. The normalized $v$ varies smoothly. For a right weight exchange the roles. This proves the required third derivative assertion including at missing edges, where one-sided derivatives suffice.

Finally, for $r=5$ choose an order-five pair $a,b$. By Section 4 all eight sites are in the same block and are partitioned into four pairs. Every other left probe $a'$ must also give order five with $b$. The voltage for $b$ is zero on six vertices, with unique nonzero extrema at the ends of $b$. Its equal value on the two ends of $a'$ is therefore that same zero. Thus $V,B$ are unchanged. The support of the $a'$ voltage has two sites and cannot touch $B$, because its boundary must be disjoint from $B$. Both sites in $A$ touch $B$, since otherwise a single vertex would disconnect $U\cup A$ from $V\cup B$. Hence $a'$ has exactly the ends of $a$. The right probes likewise repeat $b$. Under variations of just these two couplings, the two voltages rescale, the supports stay fixed, and $T_{cf}$ stays zero by the inverse update, since the two voltages vanish on the boundaries. Thus all mixed derivatives of $c_1,c_2$ vanish by Sections 2–4 (positive increments suffice). This proves the cumulant claim through order five. Finite nonnegative sums follow by bilinearity.

## Examples of sharp orders

Use $n=3$, unit edge weights and no other edges. A single bridge with the same probe twice gives order two. For orders three, four and five take respectively two, three and four layers of two sites, with every consecutive pair of layers joined by all four edges. Probe the two end-layer overlaps. The end contrasts are antisymmetric modes supported on their layers. With two layers (2) is strict. With three the boundary pairs coincide. With four the two boundary contrasts decouple in the Gaussian limit and (2) on the middle layers is strict. The leading coefficients are checked independently by a radial calculation in [checks.md](checks.md).
