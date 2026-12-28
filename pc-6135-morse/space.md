# Part III. A separate three-dimensional result for steep Morse wells

## 1. Statement and inputs

Fix $d=3$, the physical length unit and the potential
$$
M(r)=e^{-2a(r-1)}-2e^{-a(r-1)} .
$$
For every sufficiently large **fixed** $a$, the free-space comparison and the typical-center conclusion of Part I hold with a relaxed hexagonal close packing (HCP) in place of the triangle lattice. Here we give an asymptotic sufficient family. We do not compute a numerical lower threshold for $a$. The planar result does not use this argument. There is no assertion about the ordinary three-dimensional 12–6 potential.

We use the classical three-dimensional kissing number 12 and the characterization of packings with twelve contacts everywhere by [Hales, Theorem 1 and the discussion immediately before it](https://arxiv.org/abs/1209.6043). In particular they are Barlow packings, made of stacked triangular layers. We use the local chart method of [D. Goel, §§2–3, especially Lemmas 2.1, 2.2 and 2.4](https://hexagonmath.org/pdf/2612.06405v1), who treats steep inverse powers with attraction. We give the geometric estimates used here below, including the argument for growing neighborhoods. The interaction here is bounded at zero, has an exponential tail, and the comparison is only at zero external pressure. We use no density or positive-pressure conclusion of that paper.

Constants below may depend on the fixed geometric collars. All little-oh estimates in §§2–6 are as $a\to\infty$, uniformly in the finite configuration and its size. A polynomial times $e^{-\beta a}$ is $o(e^{-\beta' a})$ when $\beta'<\beta$. All counts of edges are unoriented.

## 2. The competing scales and the reference crystal

Use horizontal primitive vectors $v_1,v_2$ of length $z_1$ at angle $60^\circ$, $w=(v_1+v_2)/3$ and $h=(z_2^2-z_1^2/3)^{1/2}$. Stack copies of the horizontal lattice with heights $jh$ and shifts $0,w$ alternating with the parity of $j$. Denote the resulting set by $P(z)$. Call the six in-layer and six adjacent-layer nearest bonds contacts, of lengths $z_1$ and $z_2$ respectively. For $z$ near $(1,1)$ this label is unambiguous. The space group acts transitively on the sites (in particular one can exchange the layers by inversion around a bond midpoint), and transitively on the unoriented edges of each type. These facts follow from translations, order-three rotations, reflection across a layer and inversion. The period group is the horizontal lattice plus vertical period $2h$. A shift by an odd number of layers would require $2w$ to belong to the horizontal lattice.

Write the reference energy per particle as
$$
e(z)=3M(z_1)+3M(z_2)+W(z),
$$
where $W$ counts half the noncontact interactions from one site. At the unit parameters the first noncontact distance is $\sqrt2$. For $|z_i-1|\le .1/a$ the sum defining $W$ and its derivatives through order two are $O((1+a)^2 e^{-a(\sqrt2-1)})$. Indeed each separation vector is changed by a common diagonal stretch and its first two parameter derivatives are bounded by a constant times its original length. Sum in distance shells with polynomial counts, bounding the finitely many shortest shells directly. On this square the contact part has Hessian at least $c a^2 I$ and a gradient pointing out on each face. There is a unique interior minimizer $z^*$ there. Write
$$
P=P(z^*),\quad W_*=W(z^*),\quad e_*=e(z^*),\quad
R=\sqrt{8/3},\quad \epsilon=e^{-a(R-1)},\quad \rho=e^{-.40a}.
$$
Then $|z^*-(1,1)|+|M'(z_1^*)|+|M'(z_2^*)|=O(\rho)$, $M(z_i^*)=-1+o(\epsilon)$, and $3M'(z_i^*)+\partial_i W(z^*)=0$. Here $\rho^2=o(\epsilon)$ is critical.

Fix a small $\delta>0$ as specified below, independently of $a$. For $|r-1|\le\delta$ and $z=1,z_1^*,z_2^*$ there is a uniform constant $c_0>0$ with
$$
 M(r)\ge M(z)+M'(z)(r-z)+c_0(r-z)^2 .                                      \tag{8}
$$
On $|r-1|\le .1/a$ use the Hessian bound. Outside it, $M(r)+1=(1-e^{-a(r-1)})^2$ is bounded below by a positive constant and both the change in the reference value and the tangent contribution are $o(1)$.


## 3. Defects and their counts

First reduce to separation $1-\delta$. If some pair violates this separation let $m\ge2$ be the maximum occupancy of an open ball of radius $1-\delta$ centered at a particle, counting its center. Delete such a maximizing center for this comparison. Each of the other $m-1$ occupants supplies at least $\tfrac12 e^{2a\delta}$ for large $a$. Each cube of fixed diameter below $1-\delta$ contains at most $m$ particles, and the total negative contribution at the center has magnitude at most $C m$, by $M\ge-1$ locally and exponential decay on the outer shells. Thus the energy drops by at least 1 per deleted center. Iterate. In the following let $N$ denote the remaining number, and account for removed particles at the end.

Join pairs at distance $\le1+\delta$. By compactness and the kissing bound all degrees are $\le12$ for small $\delta$. Put
$$
m_0=\#\{x:\deg x<12\},\qquad v=6N-\#\{\text{edges}\}\ge m_0/2.
$$
We record details of the fixed local geometry.

* Given a fixed large radius and small matching tolerance, every site with only degree-12 sites within a sufficiently large fixed collar has a Barlow chart on that radius, if $\delta$ is sufficiently small. Otherwise let collars grow to infinity and $\delta$ decrease to zero. Separation and diagonal compactness give a rooted packing with twelve neighbors at every site. The cited Hales result contradicts the failure of matching. Allow one extra unit of chart radius to include points on either boundary. All ideal contacts match actual contacts on the interior, since every interior degree is 12 and the ideal noncontacts start at $\sqrt2$. The finitely many possible finite layer patterns give consistent contact and shell identifications on overlaps.
* In a Barlow chart layers have offsets in the three cosets $0,w,2w$ at unit parameters, with consecutive offsets distinct. The rooted star is hexagonal (H) if the two adjacent offsets coincide, cubic (F) otherwise. These types have respectively three and six antipodal pairs. In an H star the three antipodal pairs pick out the horizontal plane. In every Barlow chart each site has six noncontacts at $\sqrt2$, and $k_x\in\{0,1,2\}$ at $R$ according as the layers two above and two below repeat its offset. The remaining noncontacts have distance $\ge\sqrt3$. Indeed in each adjacent layer the first two squared horizontal distances are $1/3,4/3$, each threefold, with squared height $2/3$. Two layers away the squared height is $8/3$ and the next possible horizontal contribution after zero is at least $1/3$. These counts and types are stable as labels on sufficiently accurate charts. The vertical count is the number in the $R$ shell even if a layer presentation is nonunique.
* A fixed patch and its enclosing cells can be aligned to within $C$ times the maximum contact length error from the unit chart. This follows by using a face-connected cover by complete tetrahedra and octahedra in the Barlow tiling. Between successive layers the upward and downward triangular holes give tetrahedra with three vertices on one layer and octahedra with three on each, with the same triangular faces at interfaces. A finite face-connected enlargement suffices by following paths across faces in this tiling. One can first choose a fixed region to be controlled and then enlarge the required chart. Each cell is infinitesimally rigid. For an octahedron at $\pm e_i$ write velocities as $a_i\pm b_i$. Vanishing variations along the four bonds between axes $i,j$ give $(a_i-a_j)_i=(a_i-a_j)_j=0$, $(b_i)_i+(b_j)_j=0$ and $(b_i)_j+(b_j)_i=0$. Hence all $a_i$ agree and the matrix of $b_i$ is skew. For a tetrahedron the affine velocity field has zero symmetric part by testing its six edges. Fixing a rigid frame gives invertible cell length coordinates by the inverse function theorem. Propagation across a common nondegenerate face preserves the bound, with the side chosen by the chart. The argument and its infinitesimal version apply uniformly to reference cells near the unit cells.

Choose fixed charts sufficient for these arguments on a ball of radius 40 with a collar of complete cells. Choose the tolerance so all first two noncontact shells remain above $1.405$ and all later ones above $1.70$. Choose the corresponding $\delta$ and collar radius $L_0$. Sites within $L_0$ of a deficient site are exceptional, numbering $O(m_0)$. All other sites have charts. Put
$$
B=\sum_{\text{nonexceptional }x}(2-k_x),\qquad H_0=m_0+B .
$$
Mark the exceptional sites, all other F sites and all sites contributing to $B$. The number marked is at most $C H_0$. Indeed a nonexceptional F site with no exceptional site nearby has a neighbor in an adjacent layer missing at least one vertical return, as seen in the same chart. Bounded occupancy gives the count. Outside a sufficiently large fixed neighborhood of the marks the chart is pure HCP throughout its needed interior, because successive H conditions force a two-periodic layer sequence. Adjacent pure charts agree up to a space-group symmetry on their common complete stars. In fact the antipodal pairs determine the basal lattice and the other contacts determine the repeating coset. Finite star permutations and compactness give the same label agreement for the approximate charts, also for nearby $z^*$.

Take a fixed collar of the marks, large enough for these pure stars and their complete cells, and call its sites bad. Enlarge it if necessary by a fixed amount. It contains all exceptional sites and all sites contributing to $B$, and has size $O(H_0)$. Assign to each edge between two good sites its corresponding relaxed reference length $\ell_e=z_i^*$, and assign $\ell_e=1$ otherwise. Define
$$
u_e=r_e-\ell_e,\qquad Q=\sum_e u_e^2 .
$$
In the interior, all contact lengths in a chart are now compared with the same relaxed reference. Counting the two types by half stars away from the collar, the errors in their counts relative to $3N$ are $O(H_0)$. Equation (8), with the common value $-1$ separated first, yields
$$
 E_{\rm contact}\ \ge\ N(e_*-W_*)+v+c_0 Q+\sum_e M'(\ell_e)u_e-o(\epsilon)H_0.   \tag{9}
$$
The term $v$ has coefficient one even for boundary sites.


## 4. The local noncontacts and the stacking gain

Take a smooth nonincreasing cutoff $\chi$, equal to one up to 4 and zero from 8 on, with values in $[0,1]$. Put $f_0=\chi M$ and
$$
f_D(r)=[\chi(r/(2D))-\chi(r/D)]M(r),\qquad D=1,2,4,\ldots .
$$
The sum telescopes. For convenience in the long-pair estimates use the scale $d=4D$ on the annulus $[d,4d]$. Each noncontact sum is counted by half from each root. Write $w_{x,j}$ for this half sum at $x$ for piece $j$, $W_j$ for the reference value, so $W_*=\sum_j W_j$.

For the local piece, a root within a fixed large distance of a bad site will be called a boundary root. The distance can be taken large enough for the local length expansions in §5 to use entirely good edges at all other roots. There are $O(H_0)$ boundary roots.

At an exceptional root $w_{x,0}\ge W_0-o(1)$ because noncontacts have $r>1+\delta$ and local occupancy is bounded. At any other boundary root, put $E_x=\max |u_e|$ on a fixed chart enlargement needed for the first two shells. The unit-chart rigidity estimate gives displacement $O(E_x+\rho)$. On the relevant first two shells $|M'|=O(\rho)$ by the margin above $1.405$. All remaining local terms are $o(\epsilon)$ by the next gap. The corresponding change of the perfect HCP shells from unit spacings to $z^*$ is $O(\rho^2)+o(\epsilon)$. Consequently
$$
 w_{x,0}\ge W_0+\tfrac12(2-k_x)\epsilon-C\rho E_x-o(\epsilon).
$$
Indeed a missing distance $R$ removes half of $M(R)=-2\epsilon+\epsilon^2$. As $\sum E_x^2\le C Q$ by bounded overlap, the total linear loss here is $o(1)Q+o(\epsilon)H_0$ by Young's inequality, for example with quadratic coefficient $e^{-.05a}$. The choice works because $.80-.05>R-1$. Summed over the boundary roots this gives a gain $\epsilon B/2$ with the indicated errors and an additional $o(1)m_0$.

## 5. Linearization including arbitrarily distant pairs

We detail why no error proportional to $N$ is required. On the reference crystal root each local or annular sum and choose a contact-graph ball of radius $C d$ around the root, with $d=4$ also for the local piece. We can use larger fixed multiples than those specified below. Let a root be regular at the scale if a physical ball of radius $C_1d$ contains only good sites and every contact in that ball has $|u_e|\le c d^{-3}$. Here $C_1$ is sufficiently large compared with $C$ and $c$ sufficiently small. Denote the maximum there by $E$. For the local piece the small-error condition follows by choosing $\delta$ sufficiently small and $a$ sufficiently large, and we choose the boundary collar in §4 accordingly. The constants for chart propagation depend only on fixed-size cells and the ideal stars, so the order of choices is consistent.

For regular roots we have the expansion
$$
 w_{x,j}=W_j+\sum_e L_{x,j,e}u_e+\mathcal E_{x,j},                             \tag{10}
$$
where the linear coefficients are those on the reference graph ball carried over by the identification below. The estimates, with a polynomial $p$ independent of $a,d$, are
$$
\begin{aligned}
 \sum_e|L_{x,0,e}|+|\mathcal E_{x,0}|/E^2 &\le C\rho,\\
 \sum_e|L_{x,D,e}|+|\mathcal E_{x,D}|/E^2 &\le p(a,d)e^{-a(d-1)}.
\end{aligned}
$$
A zero error at $E=0$ is understood. We give the proof to specify both uniformity and the compatibility needed for summation.

**Identification.** In a pure region, for every direction some outgoing bond has projection at least $.62$ and length below $1.02$. At the unit H star a unit vector with horizontal and absolute vertical components $s,t$ has support at least $\max(\sqrt3\,s/2,\sqrt{2/3}\,t+s/(2\sqrt3))\ge1/\sqrt2$, and the bound persists. For target distance $\ge1.2$ such a step decreases the distance by at least $.1$ by squaring. Below $1.2$ distinct sites are joined, by the local gap. Thus a graph ball of radius $C d$ contains the Euclidean ball of radius $4d+1$ in either configuration, with sufficiently large $C$ and collar.

Fix an identification of the root star and continue to neighboring stars in its two-step chart. This identification is unique once the common complete star is matched, up to a reference symmetry already fixed by that star. In detail, a complete labeled star spans the ambient space, and any accurate matching between the two overlapping unlabeled stars realizes an actual star symmetry by the finite-permutation argument in §3. Upon alignment the error of each fixed-size chart is $O(E)$ by the fixed-cell argument at $z^*$. Along a continued path the orthogonal parts of successive alignments change by $O(E)$ from the spanning overlap. Relative to the initial frame each step thus incurs $O((1+j)E)$ error at step $j$, giving displacement $O(d^2 E)$ over $O(d)$ steps. Two paths ending at the same site must give the same image, by separation and small $c$. The same argument starting in the reference gives the inverse. Allowing a fixed number of extra steps includes edges joining boundary vertices. Continuing an identification from an interior star gives the same identifications on smaller balls inside this larger collar, up to the initial reference symmetry. This proves the needed chart assertion without assuming an infinite global labeling.

**Linear functionals.** On the reference graph ball let $V$ be an arbitrary velocity field, $\lambda_e(V)$ its first length variations on contacts and $m=\max_e|\lambda_e(V)|$. In each complete patch along a path to a reference point $y$ at distance $\le4d+1$ it differs from an infinitesimal rigid motion by $O(m)$ by §3. These paths can be taken well inside the graph ball by the projection estimate. Overlaps make successive skew matrices differ by $O(m)$. Subtracting the initial rigid motion and summing the velocity differences along the path gives $|\lambda_{xy}(V)|\le C d^2 m$. Thus the functional factors through the vector of contact variations. Extend from its range in the sup norm by finite-dimensional Hahn–Banach, getting coefficients of sum norm at most $Cd^2$. Choose one such extension per ordered-pair orbit, average over the finite stabilizer and transport by the space group. This fixes equivariant coefficients once for each scale, independently of the actual configuration.

Apply this linear identity to the actual displacement in the initial frame. The difference between an actual length change and its first variation is $O(d^4 E^2)$ by the displacement bound and separation. Thus the root-to-$y$ distance change is a linear form in the actual $u_e$ with error $O(d^6 E^2)$. All relevant points correspond under the chart. For a pair entering or leaving a cutoff, Taylor's theorem applies to the entire smooth cutoff function, including the zero part. On a long annulus the first two derivative bounds are $p(a,d)e^{-a(d-1)}$ everywhere. For the local piece the segment between two corresponding noncontact lengths stays above $1.405$. There are $O(d^3)$ pairs at a root within this range. Multiplying by the half weights and Taylor expanding proves (10).


## 6. Cancellation and conclusion

For one piece $j$ on the reference graph, sum the root coefficients $L_{x,j,e}$ over all roots at a fixed edge. The sum is finite and has a common value $b_{i,j}$ for edges of type $i$, by equivariance. Vary $z_i$ with the other variable fixed. Every contact of that type has speed one in length, every other contact speed zero, and the derivative at each root is $\partial_i W_j$. Double counting root-edge incidences per period gives
$$
 3 b_{i,j}=\partial_i W_j,\qquad
 \sum_j b_{i,j}=-M'(z_i^*).                                                   \tag{11}
$$
For instance one can perform the finite sum for $j$ on a periodic cell so large that no root chart wraps onto itself, lifting all its displacements from $P(z)$. There are three edges of each type per site. The annular coefficient bounds times $O(d^3)$ roots ensure absolute convergence and justify summation and differentiation. Assign the comparison coefficient zero for edges given reference 1, retaining the convention that edge type is by its label even in case of coincident reference lengths.

We justify using (11) on the finite graph.

1. For the local piece every edge outside a fixed enlarged collar of the bad sites sees the full sum. Indeed the fixed chart can be constructed several times larger than any one root support by decreasing $\delta$ and enlarging the initial fixed collar as necessary. Every contributing root lies within $Cd$ contact steps of the edge. All such identifications then occur in a single compatible chart and conversely all required reference roots occur. This also follows from the path proof for a larger constant multiple and a smaller fixed $c$. The $O(H_0)$ other edges have coefficient mismatch $O(\rho)$ including when one of the roots was treated by the boundary bound. Young's inequality as in §4 bounds their total cost by $o(1)Q+o(\epsilon)H_0$. Regular local quadratic errors sum to $O(\rho)Q$ by bounded overlap.
2. For scale $d=4D$ the irregular roots and possibly mismatched edges number at most
$$
 C d^3(H_0+d^6 Q).
$$
Indeed take a collar several times larger than $C_1d$, declaring exceptional also the neighborhoods of edges with $|u_e|>c'd^{-3}$ for a smaller fixed $c'$. There are at most $(c')^{-2} d^6 Q$ such edges. Separation bounds both site counts and edge counts in any of these neighborhoods by $C d^3$. Outside them, a common larger chart covers all contributing root charts for that edge. We choose $c'$ small enough to apply §5 on this larger multiple, so path consistency identifies each contribution with its ideal one in both directions. The number of incident root expansions at any edge is $O(d^3)$ even if their charts are inconsistent, by the physical bound on the length of a contact path. Each bad root value, ideal value, or coefficient mismatch is bounded by a polynomial in $a,d$ times $e^{-a(d-1)}$, by separation, the cutoff and (10). Here $|u_e|$ is bounded. Also the sum of $E^2$ on regular roots is at most $C d^3 Q$, by counting how often one edge can supply the maximum. Hence all annular errors together cost $o(\epsilon)(H_0+Q)$, since the dyadic sum starts at $d=4$.

Add (9), §4 and (10), using (11). This gives
$$
 E_M\ \ge\ N e_* + v+\tfrac12\epsilon B+c_0 Q
             -o(1)(m_0+Q)-o(\epsilon)(m_0+B).
$$
For all sufficiently large $a$ the last terms can be absorbed and the excess is at least $c(m_0+Q+\epsilon B)$. Restoring any deleted centers adds at least $1-e_*>0$ to the excess per deletion. This proves stability and the claimed lower bound for every configuration.

Since $M$ is eventually strictly negative and $M'(0+)<0$, finite minimizers exist as in Part I, §6. Trial patches of $P$ with boundary fraction tending to zero give the matching energy per site by absolute summability. One can use integer cubes of complete period cells, filling the remainder from the next outer shell. For fixed $a$ the excess being $o(N)$ forces $m_0,B,Q=o(N)$ and only $o(N)$ possible deletions. On every fixed ball the proportion of retained centers seeing a bad site, a deleted particle or an edge with $|u_e|$ above any fixed positive tolerance tends to zero, by separation of the retained set. The same occupancy estimate works around each deleted particle regardless of its position. A diagonal selection gives growing pure balls with errors small enough for §5 and $d^2E\to0$. Pass to a subsequence of orthogonal frames and translate the centers to zero. The charts cover both physical and reference balls and the displacements vanish locally. This is the unscaled local weak convergence required. The selection can be made within any prescribed positive fraction of centers, giving typical-center convergence as in Part I. The full rank-three period group was determined in §2.

The order of limits matters for this argument. The coefficient of a stacking error can be exponentially small. No uniform assertion for $a$ growing with particle number follows.

