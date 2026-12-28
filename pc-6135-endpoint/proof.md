# Stability of planar free crystals under smooth changes of the force law

## 1. Results

Write $E_V(X)=\tfrac12\sum_{i\ne j}V(|x_i-x_j|)$ for a finite set of $N$ free particles, $\Lambda$ for the triangular lattice of unit spacing, and $e_V(a)=\tfrac12\sum_{z\in\Lambda}'V(a|z|)$, omitting zero. All changes of units below are fixed for each potential. A sequence of crystals is understood locally at particle centers, without rescaling with $N$.

**Theorem A (arbitrary radial perturbations).** In two dimensions take either of these reference potentials $V$.

1. $A r^{-p}-B r^{-q}$, with $A,B>0$ and real $p>q>2$.
2. An ordered exponential sum
$$
 V(r)=\sum_{j=1}^m c_j e^{-\lambda_j r},\quad
 0<\lambda_1<\cdots<\lambda_m,\quad c_1,\ldots,c_k<0<c_{k+1},\ldots,c_m,
 \quad 1\le k<m,\quad V(0)>0,\quad I_2>0,                       \tag{1}
$$
where $I_d=\sum_j c_j/\lambda_j^d$.

Fix $\nu>4$. For all sufficiently small $C^2$ radial perturbations $W$ in the norm
$$
 \|W\|_\nu=\max_{0\le j\le2}\sup_{r>0}(1+r)^{\nu+j}|W^{(j)}(r)|,             \tag{2}
$$
there is a unique minimizing lattice spacing $a>0$ for $V+W$. All finite configurations satisfy
$$
 E_{V+W}(X)\ \ge\ N e_{V+W}(a).
$$
The infimum is $N e_{V+W}(a)+o(N)$. For every sequence attaining this limit per particle and every fixed vague neighborhood of the rotations of $a\Lambda$, the fraction of particle centers outside that neighborhood tends to zero. Here one tests the configuration translated to put that particle at zero. In particular the conclusion of [PC-6135](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/) follows for every sequence of exact minimizers. The period group of a limiting lattice is the lattice itself. If $V+W$ is eventually strictly negative, minimizers exist for each $N$. In particular one may take any sufficiently small smooth compactly supported radial perturbation. The radius of the neighborhood in (2) depends on the reference and $\nu$. No numerical size for it is claimed. For the catalogue take smooth potentials on the open positive axis with a repulsive core and an attractive well.

The perturbation need not be analytic, supported between lattice shells, pressure preserving, or a signed Gaussian mixture. In particular the well and all lattice shell readings may change. The main point is a finite-configuration estimate for a general pressure-balanced perturbation, proved in §4. It compares actual energies including the free boundary.

**Theorem B (endpoint).** For (1) without the condition on $I_2$, in dimensions $d=2,3$, stability is equivalent to $I_d\ge0$. At $I_d=0$ the minimum per particle tends to $-V(0)/2$. No translates of any subsequence of exact minimizers with $N\to\infty$ can converge vaguely to a nonzero translation-bounded counting measure. This includes full-rank periodic measures with arbitrary finite bases, including limits obtained by exceptional choices of center. See [the separate proof](endpoint.md), which uses no computer-assisted input.

For the Morse well $e^{-2\alpha(r-1)}-2e^{-\alpha(r-1)}$ the core is positive if $\alpha>\log 2$. The stable planar class crystallizes precisely for $\alpha>\log 8$, with failure at the stable endpoint $\alpha=\log 8$. In three dimensions Theorem B excludes the endpoint $\alpha=\log16$. This article leaves the general three-dimensional positive-integral regime open. It makes no claim to a new general Mie comparison or to a formal verification.

## 2. Input and choice of pressure

We isolate the non-elementary input. The pressure comparison below comes from earlier work. The all-exponent planar Mie results are due already to [Sun v1](https://doi.org/10.5281/zenodo.25592138) and [Sun and Hu v2](https://doi.org/10.5281/zenodo.25620121), Theorems 1.2–1.4. The [account of the code](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/STATUS.md#L45-L64) and [representation](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/LJ/Gen/Rep.lean#L286-L318) give the pressure-normalized Gaussian method. We use the version and quantitative contact information of [#12139, Part I §§2–4](https://github.com/DTitovAI/physics-commons-research/blob/d29b895476a0596bfa20e1282a695118b17a1832/pc-6135-morse/proof.md) and [Part II §§1–5](https://github.com/DTitovAI/physics-commons-research/blob/d29b895476a0596bfa20e1282a695118b17a1832/pc-6135-morse/certificate.md). The latter is a written lemma with a finite interval certificate. The geometric argument below does not depend on the spatial Morse result in that submission.

Work first in units with unit lattice spacing. Put $n=|z|^2$ for $z\in\Lambda$, $s_{ij}=|x_i-x_j|^2$,
$$
 S(t)=\sum_z' e^{-tn},\quad P(t)=t\sum_z' ne^{-tn},\quad
 G_X(t)=\frac{\sum_{i\ne j} e^{-ts_{ij}}-NS(t)}{P(t)}.
$$
The input says $G'_X(t)\ge0$. On the single compact interval $11\le t\le12$ it gives more. In the notation of Part I, let $b=\sqrt3/2$, $\tilde x_i=x_i/\sqrt b$, and $\phi_t(y)=\Phi_t(b|y|^2)$ for the type A minorant. With $R_t=W_{A,t}-\Phi_t$ we have
$$
 \sum_{i\ne j} R_t(s_{ij})+
 \int_{\mathbb R^2}\left|\sum_i\phi_t(y-\tilde x_i)\right|^2dy
 \le C G'_X(t).                                                       \tag{3}
$$
Indeed (4) of Part I controls the integral with the nonnegative Fourier transform to the first power, and its uniform supremum controls the square by Plancherel. The normalizing multiplier is positive and bounded above and below on this interval. The fields are uniformly rapidly decreasing and vary continuously in $t$. This follows also from Part II §§2–3 by the fixed bounded linear head solve, the uniformly convergent tail iteration and the uniform exponential envelopes of the basis integrals. The slack $R_t$ is nonnegative, bounded below positively on $[0,1/2]$, and strictly positive off the contact set of positive integers listed in Part I (1 is a contact, 2 is absent). Near 1,
$$
 R_t(s)\ge c(s-1)^2.
$$
For the last assertion use the **strict positive second-derivative** check on the two adjoining strips for the exponentially weighted slack in Part II §5, type A at $11\le t\le12$. Both contact jets vanish, the weight is bounded above and the cover is finite. Strict positivity without this second-derivative check would not suffice.

For a scaled reference profile $V(a r)$ the Laplace representation in $s=r^2$ has density $w_a(t)$. For a power $r^{-p}$ the density after scaling is $a^{-p}t^{p/2-1}/\Gamma(p/2)$. For (1) it is
$$
 w_a(t)=\frac{a}{2\sqrt\pi\,t^{3/2}}
          \sum_j c_j\lambda_j\exp[-a^2\lambda_j^2/(4t)] .
$$
These are the elementary gamma and Gaussian integrals. Each density for the full reference has exactly one crossing from negative to positive. For the sum, the ratio of positive to absolute negative contributions increases strictly from zero, by the ordering of rates. Its limit exceeds one by the core condition. All integrals against $S$ and $P$ converge absolutely by summing each unsigned term on the lattice, including its dilation derivative.

An interior minimizing spacing $a_0$ exists. For the exponential case $a^2e_V(a)\to(\int V)/(2b)>0$ at zero by Riemann summation, while at infinity the energy approaches zero from below. For Mie this follows directly from the two powers. Write
$$
 p(F)=\sum_z' |z|F'(|z|).
$$
For $F(r)=V(ar)$ this is $2ae_V'(a)=-2\int P w_a$. At any stationary spacing, using the cut $t_0$ of the density,
$$
 2\Delta_F(X):=2E_F(X)-2Ne_F(1)
 =\int_0^\infty K_a(u) G'_X(u)\,du,\qquad
 K_a(u)=
 \begin{cases}
 -\int_0^u P w_a,&u<t_0,\\
 \int_u^\infty P w_a,&u\ge t_0 .
 \end{cases}                                                        \tag{4}
$$
Subtract $G_X(t_0)$ before integrating, then use Tonelli on each nonnegative contribution. In particular $K_a$ is strictly positive on $[11,12]$.

We will use (4) also for a uniformly controlled modification. Choose a smooth nonzero nonnegative density $h$ compactly supported in an interval strictly above the cut for all $a$ close to $a_0$. Let $H(r)=\int h(t)e^{-t r^2}dt$, so $p(H)<0$. Put
$$
 F_a(r)=V(ar)+\gamma H(r),\qquad
 \gamma=-p(V(a\,\cdot))/p(H).
$$
For $a$ sufficiently close to $a_0$ the added density leaves the crossing intact by compact support and strict positivity there. The kernels in (4) remain uniformly bounded below on $[11,12]$ by continuity. Thus for each configuration a choice of $t$ in that interval makes the left side of (3) at most $C\Delta_{F_a}(X)$. This allows the reference to follow the actual spacing. No change to the singular part or to a slowly decaying tail enters the perturbation estimate.

## 3. Local defects cost energy

Fix a small accuracy $\epsilon$ once and for all. Call a site good if in the ball of radius $7/2$ about it there is a bijection, within $\epsilon$, to the triangular lattice patch with some rotation, matching the center. The radius avoids all shells. Choose $\epsilon$ small enough that all the nearest triangles in a good star have singular values between $.99$ and $1.01$ when mapped affinely from unit equilateral triangles, and their edge lengths fall in the strip controlled by (3). Their circumdisks are strictly empty by the gap in the perfect patch, also for points outside the ball. They therefore occur in every Delaunay triangulation. A good vertex is interior with six incident triangles. This elementary use of Delaunay triangulation follows by lifting to the paraboloid, where a strictly empty disk gives a triangular lower face. Collinear configurations have no good sites.

Let $B$ count the bad sites and let $\mathcal T$ be the triangles with all three vertices good in a fixed such triangulation. For each $T\in\mathcal T$ write $d_T^2=\sum_{e\subset T}(|e|-1)^2$. Then
$$
 B+\sum_{T\in\mathcal T}d_T^2\le C\Delta_{F_a}(X).                     \tag{5}
$$
The triangle term follows from (3), since an edge is used at most twice. The ordered count of pairs with squared distance at most $1/2$ is likewise at most $C\Delta_{F_a}$. Discard the incident centers from the count still to be bounded. The remaining centers are separated by $1/\sqrt2$.

For each remaining center $i$ localize both costs in (3) with weight $(1+\text{distance from }i)^{-6}$, using the first particle of an ordered pair for its location. Use the same length units throughout, changing the field variable by $\sqrt b$. The sum of these localized costs is at most a constant times (3) by separation. We claim that at a remaining bad center the localized cost is bounded below by a fixed positive number.

Otherwise translate a sequence of such centers to zero with cost tending to zero and take $t$ converging in $[11,12]$. On a ball of radius $L\ge1$ the counts are bounded by $C L^2+C(1+L)^6$ by partition into small cells of diameter below $1/\sqrt2$ and counting ordered short pairs. On any fixed ball the short pairs eventually disappear. By compactness the limit is a simple locally finite configuration $Y$ containing zero, all of whose positive squared distances are contacts. The polynomial bound and the uniform decay of the fields give convergence on compact sets of their sums, including the tails. The zero limiting field cost implies the limiting field vanishes identically.

At each site of $Y$ summing $W_{A,t}$ over all other sites therefore gives $-\Phi_t(0)=\sum_z'W_{A,t}(n)\le-6$, by contact and Poisson summation. The value at 1 is $-1$. At integers $n\ge3$ the magnitude is bounded by $[1+(t+1)(n-1)]e^{-t(n-1)}$ by Part I §4, and at most $9n$ sites occur by separation. The sum of these bounds for $t\ge11$ is below $1/10$. Thus each site has at least six unit neighbors. The minimum angle is $\pi/3$, so there are exactly six at equal angles. A shared edge propagates the star, filling a triangular lattice, and the covering radius excludes extra sites. This contradicts failure of the fixed neighborhood test. It proves (5), and the same argument controls the count of failures of **any** fixed local test by a test-dependent constant times the gap.


## 4. A pressure identity with a quadratic error

Let $\Delta=\Delta_{F_a}(X)$. For a radial $\psi$ supported in $[R/2,2R]$, $R\ge1$, put $M_\psi=\sup(|\psi|+R|\psi'|+R^2|\psi''|)$. At $R=1$ allow support down to zero. For each triangle $T\in\mathcal T$ let $F_T$ be the linear part of the map from a unit equilateral triangle to $T$, using corresponding vertices. The trace of $F_T^TF_T-I$ is independent of the labeling. We prove
$$
 \left|\sum_{i\ne j}\psi(|x_i-x_j|)-N\sum_z'\psi(|z|)
  -\frac{p(\psi)}8\sum_{T\in\mathcal T}\operatorname{tr}(F_T^TF_T-I)\right|
 \le C R^4 M_\psi\Delta.                                               \tag{6}
$$
The same triangles and the same trace occur at **every** range.

### 4.1 Local charts and exceptional particles

A good site is deep at range $R$ if there is no bad site within $100R$. There are at most $CR^2 B$ other good sites by separation. All pairs involving a bad site at distances at most $2R$ number at most $CR^2\Delta$. For the bad-good pairs use separation of good sites. For the bad-bad pairs let $n_i$ be bad counts in small square cells of diameter below $1/\sqrt2$. Then $\sum n_i^2\le B+C\Delta$ by the short-pair estimate. Each cell sees at most $CR^2$ other cells and $2n_in_j\le n_i^2+n_j^2$. The contributions of all nondeep starting sites, including their reference sums, are therefore bounded by $CR^4 M_\psi\Delta$.

We detail the lattice charts used below. About any good vertex free of bad sites within $50R$, the physical disk of radius $30R$ is tiled by the good near-equilateral triangles. To see coverage, continue a generic segment from the starting star across its edges. Each crossed triangle has good vertices within the buffer, and its edges belong to their complete stars. A first exit through a boundary edge is impossible. Pass to limits for segments passing through vertices. Every vertex in this disk has degree six. Developing these triangles onto the unit triangular tiling gives an orientation-preserving local piecewise affine homeomorphism. Fix the first triangle and continue across shared edges. The six angles about a developed vertex add to $2\pi$, so continuation around it is trivial. Every circuit in the disk is generated by such circuits and backtracks, giving single-valued development.

The map and its local inverses distort lengths by factors below $1.02$. A local inverse $g$ on a lattice disk of radius $10R$ is obtained by lifting straight segments from the center. They cannot escape the physical disk by the length bound. Uniqueness and continuous dependence of the lift give one inverse there (cover a compact lift by finitely many inverse neighborhoods). This inverse covers the physical disk of radius $5R$: the development of a straight physical segment in that disk stays within the lattice disk, and lifting it by $g$ recovers the segment. Thus on the smaller patches the maps are honest inverse charts. For a segment of lattice length at most $3R$ from the center, the entire image has length at most $3.06R$. Overlaps used below agree up to a lattice isometry by continuation from a common triangle. These facts are local and do not assume that the entire configuration has a single orientation.

### 4.2 An individual comparison

Use a chart centered at a deep starting site. Each pair with physical distance $\le2R$ corresponds to a lattice vector $z$ with $0<r=|z|\le3R$, and all these lattice endpoints exist. Write $F(t)=\nabla g(tz)$ for $0<t<1$ where defined. Along a shared edge use the mean of the two **quadratic forms** below, whose evaluations on the tangent coincide. Put $v(t)=F(t)z$, $d=|\int_0^1 v(t)dt|$. Then
$$
 \psi(d)-\psi(r)
 = \frac{\psi'(r)}{2r}\int_0^1 z^T(F(t)^TF(t)-I)z\,dt+\mathcal E.
$$
In fact the integral is $d^2-r^2+\int|v-\int v|^2$. Taylor's formula and $|d-r|\le\int|v-Oz|$ give, for any fixed rotation $O$,
$$
 |\mathcal E|\le C M_\psi r^{-2}\int_0^1|v(t)-Oz|^2dt.
$$
Here $r\le3R$ and the coefficient of the squared length error is bounded by $C M_\psi(1/R^2+1/(rR))$.

Each triangle matrix differs from a rotation by at most $C d_T$. Indeed its three edge-length squares determine the three entries of $F_T^TF_T$ by polarization, and the singular values stay near 1. Across an edge the chosen rotations differ by at most $C(d_T+d_{T'})$ in norm, since the edge images agree and in two dimensions the image of a unit tangent determines a rotation. The triangles touched by the segment, including the stars of touched vertices, form an edge-connected chain or cluster of at most $CR$ triangles by the area of a fixed-width strip. Use a rotation of the first triangle and telescope along this cluster. Cauchy–Schwarz yields
$$
 |\mathcal E|\le C M_\psi R \sum_{T\ {\rm touched}} d_T^2.               \tag{7}
$$
Any touched triangle lies within $5R$ of the deep center. In a chart based at one of its vertices, every contributing segment is represented by a straight lattice segment. Indeed the whole image, including its endpoints, is within $5R$ of that vertex by the length bound and the extra triangle diameter. All such coordinates differ only by a rigid lattice motion. There are $O(R^2)$ vector choices. For each, at most $CR$ integer-lattice starts can touch this fixed triangle, by thickening the translated segment by a bounded amount. This count includes paths along edges and through vertices. Summing (7) costs at most $C M_\psi R^4\Delta$ by (5).

### 4.3 Cancellation for each interior triangle

Sum the leading integrals by triangle, sharing edge contributions equally. If a triangle has a vertex more than $120R$ from every bad site, all possible starting points giving a contribution to it are deep, and all occur. Develop at that vertex. For any fixed $z$ with $0<|z|\le3R$, include every lattice translate of the segment $[0,z]$, assigning to this triangle the fraction of time spent in it. For almost every $t$, the sum of the weights at $tz$ over lattice starts equals membership in one orientation of unit triangles, with weight $1/2$ on edges. Indeed the translates of one triangle tile precisely that orientation, with disjoint interiors. The vector $-z$ gives the complementary orientation by inversion. Times at vertices have measure zero. The two fractions therefore add to one, also for motion along edges. All required starts lie within $3R+1$ in the chart and the buffer justifies the use of this complete count.

The integrated matrix coefficient on this triangle is consequently
$$
 \tfrac12\sum_z' \frac{\psi'(|z|)}{2|z|}zz^T = \frac{p(\psi)}8 I ,
$$
by sixfold symmetry. This proves the displayed leading term in (6). On any touched triangle with some starts missing the same argument bounds the coefficient by $C R^2 M_\psi$, since each orientation contributes at most one and $|z|\le3R$. The trace term itself obeys the same bound per triangle. There are at most $CR^2B$ triangles in $\mathcal T$ outside the interior count by separation and the degree bound. This proves (6) even for configurations consisting entirely of boundary regions.

### 4.4 Removing cutoffs and permitting the lattice spacing to move

Use a smooth dyadic partition of unity on $[0,\infty)$ with a first piece near zero and pieces at $R=2^k$, $k\ge1$. For example take differences of nested cutoffs equal to one up to 1 and zero above 2, dilated successively. For $\Psi$ of finite norm (2) the pieces have $M_\psi\le C\|\Psi\|_\nu R^{-\nu}$. All lattice sums and pressure sums converge absolutely. The same trace factor occurs in all pieces. Hence for $p(\Psi)=0$,
$$
 |E_\Psi(X)-N e_\Psi(1)|\le C_\nu\|\Psi\|_\nu \Delta_{F_a}(X),            \tag{8}
$$
since $\sum_{k\ge0}2^{(4-\nu)k}<\infty$. This estimate does not require a bound on the diameter or a priori separation of minimizers.

At the reference minimizing spacing $a_0$, (3)–(5) imply the typical-center conclusion for vanishing specific excess. Lattice patches of any fixed spacing $a'$ realize $e_V(a')$ per particle in the large-size limit by absolute summability. Two different minimizing spacings are thus impossible, as the typical interior patches at $a'$ could not converge to the lattice of spacing $a_0$. In particular $a_0$ is a strict minimum. Minimize $e_{V+W}$ on a small closed interval around it. As $\|W\|_\nu\to0$ uniform convergence on the interval forces every such minimizer into the interior and $a\to a_0$. For this $a$ put
$$
 \Psi(r)=W(ar)-\gamma H(r).
$$
Then $p(\Psi)=0$ by stationarity and $\|\Psi\|_\nu\to0$. Applying (8) in units of $a$, the new excess dominates $\Delta_{F_a}/2$ for sufficiently small perturbations. Patches of the triangular lattice indexed by nearly square integer rectangles, with partial final rows as necessary, realize the new energy per particle for every sequence of counts tending to infinity. Equations (3)–(5) therefore give the same typical-center conclusion and exclude any other minimizing spacing. Extract a subsequence by using increasingly fine local tests and compactness of the rotations. Return to physical units. This proves Theorem A, subject only to the finite-attainment assertion proved at the beginning of [the endpoint argument](endpoint.md).

## 5. Relation to other comparisons

The [earlier PC-6135 submission #6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981) includes a signed Gaussian perturbation cone. Here (6) handles changes detected at every shell with either sign, under decay and smallness, with no integral representation required for the perturbation itself. The theorem is quantitative in the order of decay needed for this proof. It makes no optimality claim about $\nu=4$. The proof uses the pressure derivative and the specific type A witnesses cited in §2. The new local estimates and the cancellation over arbitrarily long segments are the route from those witnesses to the general perturbation statement. Theorem B has a separate Fourier and replacement argument.

