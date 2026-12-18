# Two pure-state characters in one covariant Ising metastate

**Denis Titov · [PC-3540](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3540)**

## 1. Statement

Translation ergodicity of the couplings does not force a common character. At inverse temperature one there is a stationary ergodic nearest-neighbor Ising bond law on $\mathbb Z^3$, with a connected active graph, random frustration and no field, with the following property. For any $0<\lambda<1$ a measurable translation- and coupling-covariant metastate gives, almost surely in the disorder,

* probability $\lambda$ to a Gibbs state supported on one spin-flip pair of pure states,
* probability $1-\lambda$ to a Gibbs state whose pure-state law is atomless even modulo spin flip.

The two Gibbs states are spin-flip invariant. One construction uses a sequence of finite boxes with two disorder-independent boundary prescriptions. A second version has a symmetric marginal distribution for every bond and zero spatially averaged magnetization in the selected pure states almost surely. We use the covariant definition in [Newman, Read and Stein, Definitions 3.1–3.2 and Sec. IV](https://arxiv.org/abs/2204.10345), on a full-measure disorder space stable under finite modifications.

The law has **correlated** couplings. The cancellation is tuned at one temperature. This answers the existence alternative in the stated class. It leaves open the question for independent Edwards–Anderson bonds, for a prescribed periodic boundary protocol, and for a generic range of temperatures. No assertion of a replica-symmetry-breaking phase is needed.

## 2. A connected signed network

Use energy $-\sum_{ij}J_{ij}\sigma_i\sigma_j$, with $\sigma_i=\pm1$. First give coordinates before a uniform random translate. At heights $4k$ take full horizontal square lattices, with independent bond strengths uniform on $[2,3]$. Write
$$
 \Delta=\min_{2\le K\le3}\{K-\operatorname{arctanh}(\tanh K\,\tanh 9)\}>0.
$$
Tessellate each gap between planes by columns of footprint $2$ by $2$, based at $(2i,2j)$. Coordinates in one column are relative to $(2i,2j,4k)$. Join the plane sites $(0,0,0)$ and $(0,0,4)$ respectively to $a=(0,0,1)$ and $b=(0,0,3)$ by positive terminal bonds with strengths uniform on $[\Delta/8,\Delta/4]$. Connect $a$ and $b$ by three internally disjoint paths.

| Path | Interior sites, in order | Product of edge $\tanh J$ |
|---|---|---|
| direct | $(0,0,2)$ | $d$ |
| x | $(1,0,1),(1,0,2),(1,0,3)$ | $-p$ |
| y | $(0,1,1),(0,1,2),(0,1,3)$ | $\epsilon q$ |

At each height $h=1,2,3$ join $(1,1,h)$ as a leaf to $(1,0,h)$ by an independent positive bond uniform on $[1,2]$. Other bonds are zero.

Here are precise sampling rules. Use $\tanh J$ magnitudes independently uniform on $[1/2,3/5]$ on path x and $[1/4,1/3]$ on path y. Their respective products of magnitudes are $p,q$. The sign of the last edge of x is negative, that of the last edge of y is an independent fair $\epsilon$, and all previous edges are positive. Put
$$
 d=\frac{p-\epsilon q}{1-\epsilon pq}.
$$
We have $0<q<p<1$ and $0<d<1$. With an independent $r$ uniform on $[1/2,3/4]$ take the direct path factors $r,d/r$ in order. Indeed $d\le (3/5)^4+(1/3)^4<1/2$ for $\epsilon=-1$ and $d<p$ for $\epsilon=+1$. Make independent choices across cells. All couplings are bounded.

Translate the entire construction by a uniform element of $\{0,1\}^2\times\{0,1,2,3\}$. Conditional on an offset the sublattice translations are ergodic by the independent block construction. Full translations act transitively on the offsets. This proves stationarity and ergodicity. The active graph is connected, covers all sites and has a positive density of frustrated loops. In particular, the direct-x loop is frustrated and the direct-y loop has a random sign. No change of spin signs makes this a ferromagnet.

For fixed bonds, a sitewise Ising sign symmetry must be constant along every active edge. Almost surely even a permutation of sites combined with signs cannot supply further symmetries. All active absolute strengths are distinct, by the continuous draws and conditioning on $r$ for the dependent edge (equality to $r$ also has probability zero). A permutation would fix each active edge as an unordered pair, hence each vertex by connectivity. Independent plane flips will be a symmetry of a **marginal**, not a global spin symmetry of this Hamiltonian.

## 3. Exact cancellation, Gibbs states and purity

Summing the interior spins of a path with fixed end signs $s,t$ gives a positive constant times $1+st\prod_e\tanh J_e$. Expand each edge weight as $\cosh J_e(1+\sigma_i\sigma_j\tanh J_e)$. The empty set and the whole path are the only choices of even degree at the interior vertices. Leaves only contribute constants. This is the elementary decoration transformation, cf. [Strečka](https://arxiv.org/abs/1007.1870).

For $u=st$ the three paths thus give
$$
 (1+du)(1-pu)(1+\epsilon qu)
   = 1-\epsilon pq+d(\epsilon q-p)
       + u\,[d(1-\epsilon pq)+\epsilon q-p].
$$
The coefficient of $u$ vanishes. After summing $a,b$ with their terminal bonds the cell weight is constant for each of the four choices of the two **plane** spins.

It follows that restriction to all planes is an affine bijection from full Gibbs measures onto Gibbs measures of the decoupled planes. In detail, conditional on the planes the finite cells have independent Gibbs kernels fixed by their terminals. The DLR equations for any finite list of whole cells force exactly these conditional laws. For a finite set of plane spins include every cell incident to them in the update. Summing the cells gives precisely the plane specification. Conversely attach the independent kernels to any plane Gibbs law. In such enlarged updates the normalizers of the cell kernels are constant in the plane endpoints, giving the full finite-volume Gibbs conditional law. Smaller updates follow by consistency. These arguments cover every finite set by adding any other cells it meets. Both directions preserve convex combinations, hence also extremality.

For each plane let $\alpha_k^\pm$ be its plus and minus boundary limits. We recall the ingredients to allow inhomogeneous bonds. Ferromagnetic monotonicity gives the maximal and minimal Gibbs measures, measurable as box limits. Maximality implies extremality since every increasing cylinder test in a convex decomposition must attain its upper bound on both components. Similarly for minimality. The plus state has strictly positive magnetization at every site. For example, the Peierls bound for a negative spin is at most
$$
 4\sum_{n\ge4} n 3^{n-1} e^{-4n}<1/2.
$$
An enclosing dual contour has a crossing on a fixed half-line within $n$ steps, at most four initial orientations and at most three choices per subsequent step. Use a fixed noncrossing resolution at multiple vertices. Flipping its interior costs the probability factor at most $e^{-4n}$ since every crossed edge has strength at least two. The bound passes to the limit. For the standard order and contour arguments see [Friedli and Velenik, Chapters 3 and 6](https://www.unige.ch/~velenik/smbook/).

For each two-sided sign sequence $s$ lift $\bigotimes_k\alpha_k^{s_k}$ to $\mu_J^s$. These states are pure. Indeed in a product the conditional expectation of a cylinder given the exterior of an expanding finite box is the product of the plane conditional expectations for product cylinders, by independence. Each converges to a constant by plane extremality and tail triviality. Linear extension and density give tail triviality of the product, and the affine bijection gives purity upstairs. The map from signs is measurable and injective by the magnetizations. Global reversal sends $s$ to $-s$.

Set
$$
 G_J=\tfrac12(\mu_J^{\mathbf+}+\mu_J^{\mathbf-}),\qquad
 F_J=\int\mu_J^s\,d\pi(s),\qquad
 \kappa_J=\lambda\delta_{G_J}+(1-\lambda)\delta_{F_J},
 \tag{1}
$$
where $\pi$ is fair iid on the layer signs. These displayed pure-state laws are the extremal decompositions by uniqueness for Gibbs measures. Every orbit has at most two sign sequences, hence zero $\pi$-mass. The laws are translation covariant, including relabeling or shifting the plane indices. For instance the correlation of sites in two different planes is strictly positive in $G_J$ and zero in $F_J$.

## 4. Two boundary prescriptions independent of the couplings

This step also gives a common measurable definition on locally modified samples. Use the induced graph in $[-n,n]^3$ with free top and bottom and pin the lateral shell $\max(|x|,|y|)=n$. Average **normalized** finite-volume Gibbs measures over the following prescribed signs on the shell.

* Use one common fair sign for all heights.
* Use one independent fair sign per interval $[4j,4j+3]$ of integer heights, constant around the shell in that interval.

Both rules are fixed before the disorder is drawn. Each interval contains exactly one plane, regardless of offset. The limits are respectively $G_J$ and $F_J$. The cut cells at a side require a check, since ignoring them could bias an entire plane.

Fix the boundary signs and any finite set of planes of interest. For large $n$ these planes are far from the top and bottom. Integrate every complete, unpinned cell incident to them. Condition on the internal spins of the remaining cells with cut or pinned interiors. They can affect free plane sites only on the inner rim of the square, since their horizontal reach in each coordinate is at most one. Each affected site has at least one pinned horizontal neighbor. Its two terminal bonds together give an extra field of magnitude at most $\Delta/2$. After reversing each plane as necessary to make its pinned sign positive, the conditional laws on the selected planes are independent ferromagnets with boundary fields
$$
 \sum_{e\text{ to the shell}}K_e+u_i,\qquad |u_i|\le\Delta/2
$$
on the inner rim. This conditional assertion uses independence of the plane interaction terms once the cut interiors are fixed. Complete cells incident to a pinned plane site are still constant after integration if their interiors are unpinned.

For a lower comparison take instead the pure plane system with the plus shell **one step farther out**. Given the original inner square, each spin on the old shell neighboring it has only one neighbor in that square. To see the induced one-site odds in the inner square, hold the other inner spins fixed and remove the site being tested. Each of its $m$ shell neighbors has cavity field at most $9$ from its other three neighbors. In the ratio of shell partition functions for test signs $+,-$, change the $m$ incident edges one at a time. Each factor is bounded by
$$
 \frac{\cosh K_e+\tanh(9)\sinh K_e}{\cosh K_e-\tanh(9)\sinh K_e}
 \le \exp(2(K_e-\Delta)).
$$
The bound follows by conditioning on all spins except that shell neighbor and holds also after the other changes. Thus the conditional odds induced by the enlarged plus box are no larger than those of the cut-cell system at the same inner configuration. At sites off the rim the odds agree. Monotone single-site heat-bath coupling gives stochastic domination, since the upper system's update probability increases in the other inner spins. For an upper comparison simply pin the inner rim itself to plus. Both bounds tend to the plus state on each fixed plane. The bounds hold uniformly in the conditioning and give the joint product limit on any finite list of planes, by taking the product comparisons. Restore their signs. The finitely many cells in a fixed observation window have their usual conditional kernels for large $n$.

Integration over the signs now gives the asserted limits by bounded convergence. In particular one can use an empirical distribution of finite-volume **states** with the first rule at a deterministic set of sizes of density $\lambda$ and the second elsewhere. This is a choice of boundary protocols. We make no claim that periodic boxes have this empirical limit.

## 5. Full coupling covariance

For any finitely supported change $D$ of nearest-neighbor couplings, including adding edges that were absent, put
$$
 R_D=\exp\Big(\sum_{ij}D_{ij}\sigma_i\sigma_j\Big),\qquad
 T_D M(f)= M(fR_D)/M(R_D).
$$
This is an invertible continuous map on probabilities in the local topology. It carries Gibbs measures to Gibbs measures by the conditional equations and preserves purity by equivalence of measures and tail triviality.

Two calibrated samples $J,J'$ from Section 2 differing at only finitely many bonds necessarily have the same offset, recognized away from the changes by the planes and the vertical attachments. We first prove
$$
 T_{J'-J}G_J=G_{J'},\qquad T_{J'-J}F_J=F_{J'}.\tag{2}
$$
For a change between two complete calibrated cells the conditional expectation of the likelihood ratio given the planes is the ratio of the two cell partition functions. That ratio is constant in the endpoints. The tilt therefore just replaces the conditional kernel. For a change of horizontal bonds in a plane, the plus and minus limits each transform by the normalized tilt, by the finite-box identity. Their two normalizers agree by spin reversal. Multiply across the finitely many affected planes and cells. The total normalizer is independent of the *entire* sign sequence. This proves (2), including the mixture over infinitely many signs.

Now take the space of calibrated samples and all their finite changes. For each such $J^*$ choose a calibrated $J$ agreeing with it outside a finite set, and set
$$
 \kappa_{J^*}=(T_{J^*-J})_*\kappa_J. \tag{3}
$$
This is independent of the chosen repair by (2) and $T_D T_E=T_{D+E}$. It has both covariances since the calibrated law of states is covariant under translations and translations intertwine tilts. The repair can be chosen measurably. Find the offset satisfying the local support and parameter relations outside finitely many bad edges or cells. It is unique. Repair each bad horizontal edge, missing zero or bad complete cell by fixed allowed values in that geometry. The test is Borel by countability, and the tilts are measurable. This gives one invariant full-measure domain for **all** finite perturbations, including those that break cancellation.

In particular, an arbitrary perturbation can change the relative pure-state weights inside $F$. If $F=\int\mu^s\,d\pi(s)$, the new weight law on the tilted components is proportional to $\mu^s(R_D)\,d\pi(s)$. Equation (3) respects this reweighting. One cannot commute an arbitrary tilt through an average of separately normalized boundary measures. Section 4 realizes the metastate at samples of the original law, while (2)–(3) establish covariance on the saturated domain.

## 6. Symmetric bond marginals

There is also an example without ferromagnetic bias in any bond marginal. Independently sample iid fair site signs $g_i$ and take $\widehat J_{ij}=g_i g_j J_{ij}$. This law is ergodic by the same sublattice argument. It is invariant under arbitrary deterministic site sign changes, and the random frustrations persist. Push (1) through the spin map $\sigma_i\mapsto g_i\sigma_i$. This gives Gibbs states of $\widehat J$ with unchanged purity and orbit counts. For the selected pure states the spatially averaged one-site expectation is zero almost surely in the joint draw. At the same time the spatial lower limit of the *mean squared local magnetization* is at least $(1-2b_0)^2/4>0$, where $b_0$ is the Peierls bound in Section 3. Indeed a quarter of sites in the limit lie on the ordered planes, and squaring removes the gauge. Conditional on $J,s$, it is an average of independent bounded centered variables over growing cubes, so the claim follows for both sign laws by the strong law and Fubini.

Here is why this defines a kernel of the **observed bonds alone**, even allowing all finite perturbations. Keep the active graph except for the final edge of each x and y path. All retained bonds were positive before gauging. This deterministic graph given the offset is connected and one-ended. Indeed the planes and the direct links contain a periodic subdivision of the cubic grid with uniformly bounded edge lengths, and all remaining vertices are at bounded distance from it by paths within their cells or planes. Outside any finite obstruction all sufficiently distant vertices connect to the same infinite component by this grid.

On this retained graph the observed signs away from finitely many defects determine $g$ up to a common sign and a finite set of sites. Two candidate signs have constant ratio on the unique infinite component after deleting their finite error sets. Only finitely many sites are left, since removing finitely many edges of a connected locally finite graph creates only finitely many components. For measurability use the offset determined as before by the support away from defects, remove a large enough box of edges for the remaining signs to have product one around every finite cycle, then propagate signs along enumerated paths from one root per component. Choose the first working box, requiring also that the untwisted sample belong to the domain of Section 5. These are countable Borel tests. Existence follows from the original gauge and the finite-change saturation.

Untwist the sample, use (3), then transform its states back. An overall sign does nothing to either symmetric state. A finite site flip $h$ acts on a Gibbs state $M$ of $K$ exactly by $T_{hK-K}M$, where $(hK)_{ij}=h_i h_j K_{ij}$. This follows by changing variables in the finite conditional distribution on the flipped sites, with the same partition function. Thus (3) removes any finite gauge ambiguity as well. Use the same gauge for two samples differing on finitely many edges, or translate it with the sample, to get both covariances. The finite-box prescriptions of Section 4 were established for the first version. We do not require disorder-independent boundary selection for the gauged variant.

## 7. Relation to the question

[Newman, Read and Stein, Sec. IV C](https://arxiv.org/abs/2204.10345) separate the character of a sampled Gibbs state from that of a metastate. [Read, Corollary 2 and Sec. VIII](https://arxiv.org/abs/2406.13071) discusses constancy under indecomposability and the possibility of mixtures. Here the joint law is decomposable in an explicit way. The marginal on bonds is ergodic. These facts coexist because the extra choice in (1) survives in the joint law. The independent-coupling hypotheses used in [single-replica equivalence](https://arxiv.org/abs/2207.10208) are absent. For example, changing just one direct bond generically leaves the calibrated support, even though the metastate transforms correctly.

The earlier [PC-4162 construction, issue 355](https://github.com/OpenRSI-Foundation/physics-commons/issues/355) used an infinite group of exact spin-sign symmetries in a mixed interaction model. That symmetry could collapse the apparent multiplicity under the orbit test here. This construction instead obtains the product of phases by summing a finite connected network at a specified temperature. The extra phase labels survive the quotient by the actual global symmetry.
