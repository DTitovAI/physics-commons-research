# A low-temperature window for a radial attractive disk gas

Denis Titov · Independent researcher · [PC-928](https://openrsi.foundation/openrsi-physics/#commons/p/PC-928)

## 1. Model and claims

In the Euclidean plane let the pair interaction, with the inverse temperature still outside it, be
$$
 \phi(r)=\begin{cases}
 +\infty&r<1,\\
 -1+(r-1)&1\le r\le R=1.01,\\
 0&r>R .
 \end{cases}
$$
All points are indistinguishable. Use Lebesgue activity $z$, i.e. the unnormalized grand sum has factor $z^n/n!$ on ordered coordinates and empty term one. Let $p_\beta(u)$ be the limiting log grand sum per unit area with
$$
 z=\beta^2 e^{-3\beta+u},\quad a=\sqrt3/2,\quad
 k=\lfloor\beta^{1/11}\rfloor,\quad \epsilon=\log(k)/k,\quad
 u_* = 2-2\log(2/3)-s_\triangle .
$$
The constant $s_\triangle$ is a limit of specified ordinary finite-dimensional volumes below. The main claims for sufficiently large $\beta$ are as follows.

* **Infinite-volume gas.** For $u\le u_*-C_0\epsilon$ the Gibbs measure is unique, including among nonstationary DLR laws. All radius-$R$ bond components are finite. The density satisfies $\rho=z+(2\pi+o(1))z^2 e^\beta/\beta$ uniformly on this half-line.
* **Pressure and density window.** Uniformly on bounded $u$ intervals,
$$
 a p_\beta(u)=(u-u_*)_+ + O(\epsilon). \tag{1}
$$
For each fixed $u>u_*$ all stationary Gibbs densities tend to $1/a$. In particular the window in chemical potential $\beta^{-1}\log z$ for any fixed intermediate density is centered at $-3+(2\log\beta+u_*)/\beta$ with error $O(\epsilon/\beta)$, with constants allowed to depend on the density.
* **An infinite-volume length scale.** There is $u_\beta=u_*+O(\epsilon)$ with a stationary DLR law of density $1/(2a)$. For any such law let $I(x)$ indicate that some center lies within $3/4$ of $x$. Then
$$
 \operatorname{Cov}(I(0),I(h))\ \ge\
 \tfrac14-C\big(\beta^{-2}+|h|\epsilon/\beta\big). \tag{2}
$$
On disks of radius $l\to\infty$ with $l=o(\beta/\epsilon)$ the local number per area converges in law to equal masses at $0$ and $1/a$. At fixed spatial scale the only limits are half vacuum and half translated, possibly randomly oriented, unit triangular crystal.
* **Finite-size transition.** On specified growing tori the empty and dense sectors exchange weights on the inverse-area scale. Their limiting odds and the complex zeros on that scale are given in Section 8.

The statements involve a single potential of fixed range. They leave open whether two infinite-volume Gibbs laws exist at the **same finite** $\beta,z$. In particular (2) only forces a growing length scale in the event of uniqueness. The torus and infinite-volume midpoints need not agree at inverse-area precision.

## 2. The two energy costs

Call a pair at distance at most $R$ a bond. Distinct neighbors of any vertex have angular separation at least $2\arcsin(1/(2R))>59^\circ$. For instance the squared chord between radii in $[1,R]$ at a given angle is separately convex in the radii. At the proposed minimal angle the corner values are at most one, including the mixed value $(R-1)^2+1/R<1$. Degrees are at most six, so the potential is stable with constant 3. For finite configurations in free space or on a sufficiently large flat torus write
$$
 M=3n-\#\text{bonds}=\tfrac12\sum_i(6-d_i),\qquad T=\sum_{ij\ {\rm bonded}} (r_{ij}-1).
$$
The weight apart from unlabelled integration is $\beta^{2n}\exp(un-\beta(M+T))$. For estimates also allow $\beta(cM+bT)$ in place of $\beta(M+T)$, $1/2\le c,b\le1$. These auxiliary weights do not change the original model in the conclusions.

Here are useful deterministic estimates. Put $U=\bigcup_i B_{3/4}(x_i)$. In a periodic box of area $A$ interpret measures intrinsically. In either geometry
$$
 c_1 n\le |U|\le C n,\qquad
 \big||U|-a n\big|\le C(M+T),\qquad
 P(U)\le C M . \tag{3}
$$
The area estimate also holds as a sum of **absolute** errors of the individual Voronoi areas clipped at $3/4$. Indeed every such cell contains a radius-$1/2$ disk. At a degree-six site all consecutive angles are between $59^\circ$ and $65^\circ$. If $t_i$ is the incident sum of stretches, the lower angle bound with $1+t_i$ in place of $R$ gives every angle $\pi/3+O(t_i)$ by summation (or enlarge the constant for $t_i\ge0.01$). The six half-planes of those neighbors cut out a polygon of circumradius at most $R/(2\cos(32.5^\circ))<0.61$ by choosing the closest direction on any ray. Its area differs from $a$ by $O(t_i)$, by perturbing the regular hexagon's half-planes. More explicitly after rotating the first normal into position their coefficients differ by $O(t_i)$, so on a fixed unit disk the intersection is sandwiched between dilates $1\pm C t_i$ of that hexagon for small $t_i$. Any other center at distance $\le 1.3$ would be within $65^\circ/2$ of one of the six and at distance less than one from that neighbor by the cosine law (check the corners of $[1,1.3]\times[1,1.01]$). Thus it cannot truncate this polygon. No exposed arc comes from a saturated site. Each unsaturated site has bounded area error and contributes at most a full circle. This proves (3). In free space it implies $M\ge c_2\sqrt n$ for $n>0$ by plane isoperimetry.

## 3. Pinned entropy and a conditioning inequality

We adapt the triangular displacement argument of [Problem 57, submission 1037](https://github.com/OpenRSI-Foundation/physics-commons/issues/1037). The proof is included because the ensemble here permits vacuum, pays for missing bonds and controls **bond stretch** directly.

Use the triangular lattice $\mathcal L=\mathbb Z e_1+\mathbb Z e_2$ with $e_1=(1,0)$ and $e_2=(1/2,\sqrt3/2)$. Let $B_j$ be its closed index rhombus $0\le i_1,i_2\le j$ and $m_j=(j-1)^2$. Pin vectors $\psi_i=0$ on its rim. For positive allowances $v_e$ on the unit edges require
$$
 d\cdot(\psi_{i+d}-\psi_i)\ge -v_e,\qquad e=\{i,i+d\},\quad |d|=1.
$$
Write $F_j(v)$ for log Lebesgue volume in the $2m_j$ interior variables and $s_j=F_j(\mathbf1)/j^2$. Summing along rows between pinned ends bounds the two independent projections, hence the polytope is bounded. Minkowski inclusion and Brunn–Minkowski give concavity in $v$, and it is increasing. Scaling gives $F_j(t\mathbf1)=j^2 s_j+2m_j\log t$. The $s_j$ are bounded: displacements in radius-$1/4$ disks work, while projecting each site onto $e_1,e_2$ and discarding diagonal conditions gives upper volume
$a^{-m_j}[j^{j-1}/(j-1)!]^{2(j-1)}$ by the row simplices.

Suppose a bounded absolutely continuous field $Y$ on a finite lattice patch has positive edge slacks $v_e(Y)=\eta+d\cdot(Y_{i+d}-Y_i)$ a.s., for one fixed $\eta$. Tile by $B_k$ rhombi using one of six rotations and one of $k^2$ offsets in that rotated tiling. Keep whole tiles inside the patch. In one tiling condition on every variable except the disjoint tile interiors. With any realization as origin, differences in a fiber vanish on each rim and satisfy the above pinned inequalities with its realized slacks (rotate back to reference coordinates). Thus differential entropy obeys
$$
 H(Y)\le H(\text{conditioned coordinates})
      +\sum_{B}\mathbb E F_k(v_B(Y)). \tag{4}
$$
Here the first entropy is that of the marginal being conditioned on. This is the maximum-entropy bound on the fiber, which holds for **every** origin in the fiber. It uses no independence. We apply it to bounded densities on bounded sets with finite entropy. The marginal densities are then bounded, and the fiber estimate also follows by inserting a positive slack regularization and passing to a limit.

Use the **same distribution** in (4) over all $6k^2$ choices. For each fixed reference edge, each physical unoriented unit edge appears at most twice over all tile occurrences. An orientation specifies the rotation, then the origin, then its offset. If $B$ now counts all occurrences and $S=\sum_e\mathbb E v_e$, concavity bounds the averaged fiber contribution by
$$
 \frac{B}{6 k^2} F_k((2S/B)\mathbf1). \tag{5}
$$

For clarity this also proves existence and a rate for the constant $s_\triangle=\lim_j s_j$. In $B_j$ with uniform pinned law and unit allowances, apply the argument to tiles strictly inside it. For fixed $k$, $B/(6j^2)\to1$ and $S=3j^2+2j$ on the whole patch by telescoping along all three directions. Slacks are positive a.s. In each tiling $r/j^2\to p_k=1-m_k/k^2$ for the number $r$ of remaining free sites. To bound their marginal entropy project onto $e_1,e_2$. In each row along $e_1$, replace successive selected projections by their differences from the preceding selected one plus the intervening index distance, starting at the pinned end. They are nonnegative with sum at most $j$ per row by the constraints out to the far pinned end. Thus their joint volume is at most $(j^2)^r/r!$. Repeat for the other projection, paying the Jacobian $a^{-r}$. The log volume divided by $j^2$ is $O((\log k)/k)$ in the limit. Hence $\limsup_j s_j\le s_k+C(\log k)/k$ by (5).

Conversely tile $B_j$ by as many aligned whole $k$-rhombi as fit. On interiors use independent pinned polytopes shrunk by $1-1/k$, and on the shared rims and leftover free sites use disks of radius $1/(4k)$, keeping outer pins zero. Each unit edge touching an interior belongs to its closed tile. The remaining allowance absorbs rim changes. The uncovered strip has $O(kj)$ sites. Dividing log volume by $j^2$ and passing to the lower limit gives $\liminf_j s_j\ge s_k-C(\log k)/k$. Together these prove $s_\triangle=s_k+O(\epsilon)$ without assuming a formula for it.

## 4. Block bound for the unlabelled integral

Put $K=k^2,\ \tau=k^{-6}$, and
$$
 q_b=u+s_\triangle+2\log(2/(3b))-2.
$$
We use free configurations in the plane or triangular flat tori with both period lengths equal and much larger than $K$. Partition by squares or $60^\circ$ rhombi of sides between $K$ and $2K$. For tori divide each period into equal intervals. These grids are only for estimates. An occupied block is **bad** if within distance $100K$ of it there is an unsaturated particle or the sum of stretches of bonds meeting that neighborhood exceeds $\tau$. Multiplicity of these neighborhoods, also for an edge, is bounded by an absolute constant $C_1$. Hence the number of bad blocks obeys
$$
 J_{\rm bad}\le C_1(2M+T/\tau). \tag{6}
$$

**A regular occupied block.** Take one center in it as a root. In the enlarged patch all degrees are six, and the angular errors around each vertex are bounded by a constant times its incident stretch. Choose the first bond direction as reference. Continuing from an incoming edge, all six directions are then identified in cyclic order up to the accumulated errors. On a simple path this error is $O(\tau)$, since each edge contributes at most twice. In particular one can follow the triangular lattice from the root out to all index sites of Euclidean distance at most $8K$ by paths of length at most $20K$. Here are details to make the chart argument explicit.

For each required index site choose a shortest index path (successive unit steps from two adjacent directions suffice). Follow it in the sample by the corresponding successive cyclic choices. Up to and including a hypothetical first repeated vertex, the error in every edge vector is $O(\tau)$: internal vertices already visited are distinct until that step. Positional errors are $O(K\tau)=o(1)$. A repeated vertex would approximate two different lattice sites at distance at least one, impossible. All steps remain in the enlarged patch. For two paths to the same target, the endpoints must coincide by exclusion. For adjacent targets the corresponding sample points are within $1+O(K\tau)<R$, so are bonded. Extending a path by one step, or using the unique neighbor in the appropriate direction, shows the edge vector itself has error $O(\tau)$. The same endpoint argument applies if this step returns to an earlier site on the path.

Round the root location within the block and the rotation to precision $1/\beta$. This gives $\exp(O(\log\beta))$ frames, with positional error still $O(K\tau)$ and edge error $O(\tau)$. Use all indices $I$ whose rounded images lie inside the block at distance at least two from its boundary. Every such site has its matched particle inside. Every particle at distance greater than four from the boundary is so matched: a nearest site has distance at most $1/\sqrt3$ in the rounded lattice, so its matched particle must coincide by exclusion. Thus only $O(K)$ particles in a strip of area $O(K)$ remain by hard-core packing. We have $n_0=|I|=\text{area(block)}/a+O(K)$ by elementary lattice counting. Indices are used solely to bound the integral. In the unlabelled integral summing over injective assignments cancels the factorial for the named points and leaves exactly the factorial for the remainder.

In frame coordinates write positions as $i+Y_i/\beta$, with the common rigid motion understood. The $\beta^2$ per matched point cancels the Jacobian. On each internal unit edge with actual length $r_e$,
$$
 v_e=\eta+d\cdot(Y_{i+d}-Y_i)\ge 1/k,\qquad
 v_e\le \eta+\beta(r_e-1).
$$
Indeed $|r_e-1-d\cdot(\Delta Y/\beta)|\le C\tau^2$ by the edge error and the unit norm expansion. Here $\eta=C_2/k$ suffices since $\beta\tau^2=O(1/k)$. Use a stretch price $b'=b-A_0\epsilon$, with $A_0$ a sufficiently large fixed constant and $\beta$ large enough for $b'\ge1/4$.

Bound the integral on these sites by $e^{u n_0+3b'\eta n_0}$ times the integral of $\exp(-b'\sum v_e)$ over $|Y_i|_\infty\le\beta$ with $v_e\ge1/k$. Use its normalized density in (4). The log integral is the entropy minus $b'S$. If the domain has zero volume the upper bound is automatic. Uniformly in tiling, $O(n_0(k/K+1/k))$ sites remain outside tile interiors, by the boundary strip width $O(k)$ and rim count. Their marginal entropy is at most that count times $2\log(2\beta)$. Also $B=6n_0(1+O(k/K))$ by counting full fundamental parallelograms. Formula (5) with $t=2S/B$ now gives log integral at most
$$
 O(n_0\epsilon)+
 \frac B6\left[s_k+\frac{2m_k}{k^2}\log t-3 b' t\right].
$$
Maximizing over $t>0$ gives $n_0(s_\triangle+2\log(2/(3b))-2+O(\epsilon))$. This is where both positional coordinates and the three bonds per interior particle enter the constant. Even granting every remaining point the ideal integration volume of the entire strip costs only $O(K\log\beta)$ in log weight. Frame choices and replacement of $n_0$ by the actual block count cost $O(K\log\beta)$ as well, uniformly for bounded $u$. Thus the block of $j$ particles costs at most $\exp[j(q_b+C\epsilon)]$. We have only kept energies of designated internal edges.

**Bad blocks and counting.** Reserve $\beta(M/4+A_0\epsilon T)$ for (6). This leaves at least $\beta M/4$ and stretch price $b'$ as above. Each bad block can be charged $C_3 K^2\log\beta$ from the reserve with arbitrarily large fixed $C_3$ by taking $A_0$ large and then $\beta$ large: $\beta\epsilon\tau\ge k^4\log k$ and $\beta\gg k^4\log\beta$. This covers even the unrestricted $j$-point ideal integral on the whole block with factor $(\beta^2 e^u)^j$, since $j\le C K^2$ by packing. It leaves a factor at most $\exp(jq_b-k^4)$ per bad block, with room to pay for choices of its count and type. For regular blocks the polynomially many counts and type choices cost $O(\log\beta)$ per block, absorbed by the $C\epsilon j$ term because $j\ge c_3 K^2$. All these upper bounds apply after fixing a pattern and then discarding cross-block restrictions, since the regular-block requirements used in the integral follow on every realization of that pattern.

We record three consequences. All unnamed constants can be chosen uniformly on a fixed bounded interval of $u$.

1. On a torus of area $A$ and period length $L$, for the weight $W_n$ of any sector, even restricted to an event $M\ge m,T\ge t$, we have
$$
 W_n\le \exp\{n q_b+C\epsilon A-c_4\beta(m+\epsilon t)\}. \tag{7}
$$
For this version use half the stretch reserve for $t$ (double $A_0$), keep $\beta M/4$ for $m$, and pay for all block choices by $O(A K^{-2}\log\beta)$.
2. For $n\ge1$ one can replace $C\epsilon A$ in (7) by
$$
 C\epsilon n + C n K^{-2}\log(e+C A/n). \tag{8}
$$
Indeed if there are $j$ regular occupied and $l$ bad blocks, $j\le C n/K^2$. Choose the regular ones by a binomial sum out of $H=O(A/K^2)$ blocks, giving log cost at most $C n K^{-2}\log(e+C A/n)$, using $\sum_{i\le d}\binom Hi\le(eH/d)^d$ for $1\le d\le H$ and cost zero for $d<1$. For bad blocks the sum is at most $(1+e^{-k^4})^H$. **We use (8) only when $A\le\beta^4$**, so this last log cost is absorbed by $C\epsilon n$. All these estimates preserve the unlabelled normalization, by the usual multinomial cancellation for disjoint blocks.
3. In the whole plane integrate over connected $n$-point configurations meeting a prescribed ball of fixed radius at most $3$. Denote this integral with $b=c=1$ by $J_n$. Then
$$
 J_n\le\exp\{n(u-u_*+C\epsilon)-c_5\beta\sqrt n\}. \tag{9}
$$
The occupied squares form a connected animal under corner or side adjacency. There are boundedly many choices of a starting square and at most $C^h$ animals and type assignments with $h$ occupied squares, by walking a spanning tree. Each regular square accounts for at least $c_3K^2$ particles, and for every bad one the spare factor $\exp(-k^4)$ pays for its share of the count. Summing over $h\le n$, or over the two type counts with this geometric penalty, costs at most $\exp(C n/K^2+C)$ after the block bounds (sum the regular count up to $Cn/K^2$, the bad count to infinity). Absorb the constant by reducing $c_5$, using (3). No independent location factor for each droplet is allowed in this connected estimate. By exact scaling in $e^u$, (9) holds uniformly for all finite $u\le u_*+1$.

## 5. Infinite-volume uniqueness on the gas side

Take $u\le u_*-C_0\epsilon$ with $C_0$ large enough that (9) gives
$J_n\le \exp(-2\epsilon n-c_5\beta\sqrt n)$. Constants may decrease in subsequent bounds.

**An exterior cannot sustain an infinite cluster here.** Fix a unit disk at the origin. For integer $j$ look at a connected component of the configuration restricted to $B_j$, meeting the unit disk, of size $n$ with $s$ vertices in $B_j\setminus B_{j-2}$. With arbitrary admissible exterior, the conditional probability of finding such a component, subject to $s\le \epsilon n/(6\beta)$, is at most
$$
 e^{\epsilon n} J_n.
$$
Indeed sum the marked component, deleting it from the remaining integral. Its interactions with the rest inside vanish, and exterior bonds contribute at most $6\beta s$ in log weight. Discard the residual restrictions on the rest, whose partition function cancels the conditional denominator. The choices of a marked subset convert the factorials to the two unlabelled factorials. This also works if several marks were possible, as an upper bound by their expected number.

If an infinite component meets the unit disk, root it at a point there. The size $n_j$ of its inside-connected part grows at least linearly for large $j$ by following an escaping path to the first exit. It is at most $Cj^2$ by packing. Its strip count satisfies $s_j\le n_j-n_{j-2}$, by inclusion of the earlier connected part. Infinitely often on the even radii $s_j\le\epsilon n_j/(6\beta)$, since failure eventually would force exponential growth. But the preceding bound summed over $n\ge c j$ and over $j$ is finite for each fixed sufficiently large $\beta$. Borel–Cantelli and countably many translated disks exclude every infinite component for every DLR law.

**Comparing two laws.** For any one law, the expected sum of a nonnegative function over ordered distinct finite components is bounded by integration against the product of the free connected configuration weights. To see this first count only components a distance $>R$ from the boundary inside a finite box. Mark and delete all of them in the DLR integral, dropping the no-cross-bond indicators. Exhaust space and use monotone convergence. This is a factorial moment bound, with no independence assertion about one system.

Take independent samples from two candidate laws, one red and one blue. Connect their monochrome components when any pair across colors is within $R$. The expected number of simple paths of $h$ components starting at a fixed unit disk is at most
$$
 2\left(\sum_{n\ge1} n J_n\right)^h .
$$
Use the factorial bound in each color, integrate from the last component backwards, and sum over the possible attachment points of its predecessor. The anchor for each integral has radius $\le 3$. The parenthesis tends to zero. Since the graph is locally finite, all components of the union are finite almost surely.

On the union components meeting a fixed bounded window and lying wholly inside a large test box, interchange red and blue. This preserves the joint conditional measure. The marked union is independent of the color names as a graph of points, the interchange is an involution, and no cross-component interaction is present. More explicitly, given the uncolored finite inside configuration, counting assignments with the two Gibbs weights is the conditional color law, by cancellation of factorials. Only components disconnected from the exterior are flipped. Taking the test box to infinity interchanges the restrictions to the window almost surely. Thus the two laws coincide. Existence is recalled in Section 6.

**Density.** The component estimate and uniqueness give a stationary density $\rho$. For $n=1$ the weight for a point in a unit area set is $z$. For each fixed $n\ge2$, $M\ge5$ on a connected finite plane configuration. At $n=2$ this is direct and for $n\ge3$ it follows from the planar bound $3n-6$ on edges. Indeed crossed straight bonds would be diagonals of a convex quadrilateral with side lengths at least one, hence one diagonal at least $\sqrt2$ by an angle of at least $90^\circ$. Collinear overlaps are precluded by exclusion. Anchored connected configurations of each fixed size have bounded integration volume. Thus for fixed $n\ge2$ their contribution to density is $O_n(\beta^{2n}e^{nu-5\beta})=o(z)$ uniformly in the half-line. For $n\ge n_0$ fixed large enough that $c_5\sqrt{n_0}>4$, sum $nJ_n$ at the upper endpoint and scale down by $e^{n\Delta u}$ for $\Delta u\le0$. The tail is $o(z)$ too. This gives $\rho\le z(1+o(1))$. By the one-point insertion identity the density of isolated points is $z$ times the void probability of a radius-$R$ disk (insert the point in the DLR integral with no neighbor). This is at least $z(1-\pi R^2\rho)$, giving $\rho/z\to1$.

In fact the remainder from components of size at least three is $o(z^2 e^\beta/\beta)$: repeat the preceding fixed-size estimate with $M\ge6$, then take $c_5\sqrt{n_0}>6$ for the tail. The estimates scale down at least cubically in $z$. The isolated-site correction is $O(z^2)$. Marking an ordered pair with the first particle in a unit-area window, inserting the two points and forbidding all their other neighbors gives the density of particles in dimers as
$$
 z^2\int_{1\le|x|\le R}e^{\beta(2-|x|)}
 \mathbb P\{B_R(0)\cup B_R(x)\text{ is empty}\}\,dx .
$$
The void probability lies between $1-2\pi R^2\rho$ and one. Each dimer has two possible first particles, exactly as required for particle density. The radial integral without the probability is
$2\pi e^\beta[(1-e^{-\beta h})/\beta+(1-(1+\beta h)e^{-\beta h})/\beta^2]$, $h=R-1$. This proves the expansion in Section 1. The isolated dimer integral itself is elementary. The uniform range reaching the shrinking window uses the connected estimate.

## 6. Bulk bounds and stationary laws

For the upper bound use (7). Since $an\le A+C(M+T)$ by (3), bounded positive $q_b$ can be handled by absorbing $C q_b(M+T)$ in the reserved energy. Equivalently repeat the proof with half the last reserve, using the other half pointwise before integration. If $q_b\le0$ drop $n q_b$. There are $O(A)$ sectors. Thus, for the auxiliary weights,
$$
 \log Z_{c,b}/A\le (q_b)_+/a+C\epsilon+O(\log(A+1)/A). \tag{10}
$$

Use tori with periods $L e_i$, $L=m(1+d/\beta)$, $d=2/3$, $m$ an integer multiple of $k$ with $m/K$ sufficiently large. For the lower bound with $b=1$ include the empty configuration and the following $m^2$-particle sector. Start at the triangular sites dilated by $1+d/\beta$. Use displacements divided by $\beta$, taking the scaled displacements in independent $d(1-1/k)$ multiples of the unit pinned polytopes in the $k$-rhombi, and in radius-$d/(4k)$ disks at each distinct shared rim site. The projected separations on all unit edges are at least one. The row bounds in Section 3 give uniform displacements $O(k/\beta)$ in physical units, so all other pairs are beyond $R$ and these edges stay within $R$. Different site boxes are disjoint, cancelling label factorials. There are no missing bonds. Using a unit norm Taylor bound and telescoping the projected displacements on the torus gives
$$
 \beta T\le m^2(3d+C k^2/\beta).
$$
The per-site logarithmic weight is therefore at least
$$
 u+s_k+2(m_k/k^2)\log(d(1-1/k))
 +(1-m_k/k^2)\log(\pi d^2/(16 k^2))-3d-O(k^2/\beta)
 \ \ge\ u-u_*-C\epsilon. \tag{11}
$$
In particular $a\log Z_{1,1}/A=(u-u_*)_++O(\epsilon+\log(A+1)/A)$ in this family.

For completeness we describe the limiting steps. For fixed parameters the ordinary pressure limit follows by partition into large square boxes of side $s$. Upper-bound cross attractions by $O_\beta(s)$ per box by hard-core packing in the boundary strip. A lower product bound uses empty corridors of width two. Shrinking a box by such a strip changes log partition functions by at most $O_{\beta,u}(s+1)$ by integrating the strip using stability and the same cross-bound, with the empty strip giving the other inequality. Uncovered edge strips of a large square or rhombus have negligible area fraction at fixed $s$, and the same estimates handle the periodic seam. Let the large domain then $s$ tend to infinity. This proves existence and boundary independence, hence (1). The identical strip argument compares the DLR conditional grand sum with its free counterpart uniformly in admissible exteriors.

Stationary torus measures have locally convergent subsequences on lifting to the plane by periodicity, by the hard core. The limits at fixed $\beta$ and convergent finite $u$ satisfy DLR. In detail, resample in a bounded box of diameter smaller than the injectivity scale with its interaction neighborhood. For bounded local continuous tests the resampled expectation is continuous under convergence of admissible exteriors with no points on the box or observation cutoff boundaries. Only finitely many exterior points can matter, and equalities at the hard core or interaction cutoff involving an integrated point have Lebesgue measure zero. Finite packing bounds, positive empty term and dominated convergence suffice. The limit is stationary so fixed box boundaries are null a.s. This proves the identities first for boxes and local tests, then by consistency and a monotone class argument. Densities pass to the limit by the same count bound. This construction also gives existence at arbitrary fixed finite activity.

For any stationary law and real $v$, Jensen applied to the change $u\mapsto v$ in a conditional box, averaged over the given law and followed by the strip limit, gives
$$
 p_\beta(v)\ge p_\beta(u)+(v-u)\rho. \tag{12}
$$
With (1) this proves convergence to $1/a$ for every fixed $u>u_*$ by taking differences on both sides entirely within the positive branch. Below the corner the limiting density is zero. Any prescribed fixed $\rho\in(0,1/a)$ occurs for a stationary law at some $u_\beta$ within $C_\rho\epsilon$ of the corner. Indeed on the indicated tori the mean density varies continuously, and the two finite-volume secants from the corner to $u_*\pm C_\rho\epsilon$ bracket $\rho$ for $C_\rho$ sufficiently large by (10)–(11) and convexity. Take tori to infinity at fixed $\beta$. Conversely (12) with $v=u_*$ proves this localization for any such stationary law on bounded intervals. Monotonicity of subgradients excludes parameters outside a fixed larger interval.

## 7. What the infinite-volume midpoint implies

For a stationary law let $\bar M,\bar T$ be the mean per unit area of the local marks $\tfrac12(6-d_i)$ and $\tfrac12 t_i$ summed over points. Uniformly on bounded $u$ intervals,
$$
 \bar M\le C\epsilon/\beta,\qquad \bar T\le C/\beta. \tag{13}
$$
Indeed change $c$ from 1 to $1/2$ at fixed $b=1$ in the conditional partition function. For the auxiliary system the one-body term is $-3\beta c$ and a bond contributes $\beta(c-b(r-1))$ to log weight. Thus the mean logarithmic increase per area by Jensen is at least $\beta\bar M/2$ in the limit. Cross-bond discrepancies have order boundary at fixed parameters. Apply (10) and (11), whose leading pressure terms coincide. For the second bound change $b$ from 1 to $1/2$ at $c=1$, now with at most a bounded shift in leading pressure. This proves (13).

By (3), stationarity and boundary strips,
$$
 |\mathbb E I(0)-a\rho|\le C/\beta,\qquad
 \mathbb E|I(h)-I(0)|\le C |h|\epsilon/\beta .
$$
For the second inequality integrate the BV translation bound on a large box, enlarging by $|h|+1$, take expectation and divide by area. Only unsaturated centers contribute boundary arcs. At half density use $\operatorname{Cov}=\operatorname{Var}(I(0))-\mathbb E|I(h)-I(0)|/2$ to obtain (2). The mean absolute difference between $a$ times particle density in a radius-$l$ disk and $I(0)$ is at most
$$
 C(1/l+1/\beta+l\epsilon/\beta),\qquad l\ge1,
$$
by the clipped cells in (3), a boundary strip, and the translation bound. For the claimed range of $l$ this tends to zero, and $I(0)$ is a binary variable with mean tending to $1/2$. This proves the stated limit in law of the spatial averages.

For fixed observation windows take a weak subsequential limit as $\beta\to\infty$. By (13), with probability tending to one every center on any fixed enlarged window has six neighbors and all their stretches tend to zero (use Markov for each fixed positive tolerance). By hard-core compactness every center of the limiting configuration has six unit neighbors. The only nonempty possibility is a translated and rotated triangular lattice: the six directions are equally spaced, sharing an edge fixes the next six, and the generated lattice has covering radius $1/\sqrt3<1$. Stationarity and the limiting intensity give vacuum probability $1/2$. Conditional on orientation, translation modulo the lattice is uniform by stationarity. There is no claim of an exact lattice at positive temperature.

## 8. A finite-volume test of the window

Use Section 6 tori with $m/K\to\infty$ and $L=o(\beta/\epsilon)$ as $\beta\to\infty$, for example $m=k^{11}$. Let $u_L$ be the unique parameter at which $Z_{1,1}=2$ (the empty probability is $1/2$). Then
$$
 |u_L-u_*|\le C\epsilon,\qquad
 Z_{1,1}(u_L+s/A)\longrightarrow 1+\exp(s/a)
 \tag{14}
$$
locally uniformly for complex $s$. At real $s$ the dense to empty odds tend to $\exp(s/a)$. For every fixed integer $j$ there is a zero at $u_L+(i\pi a(2j+1)+o(1))/A$.

To prove this, the torus isoperimetric bound and (3) give
$$
 M\ge c_6\sqrt{\min(|U|,A-|U|)} .
$$
One can use the usual relative isoperimetric inequality in the fundamental rhombus and ignore seam perimeter. If $0<|U|\le A/2$, this gives $M\ge c_7\sqrt n$. For $|u-u_*|\le C'\epsilon$ with any fixed $C'$, (7)–(8) bound this sector by $\exp(-c_8\beta\sqrt n)$ for all large $\beta$. Indeed $\sqrt n\le C L$, $\sqrt n\log(e+C A/n)\le C L$, $\epsilon L=o(\beta)$ and $L/K^2=o(\beta)$. This bound is summable with sum tending to zero.

If $|U|> A/2$, then $n\ge c_9 A$. At $u=u_*-C'\epsilon$ with $C'$ large enough, (7) makes the sum here tend to zero. At the opposite endpoint (11) gives a weight tending to infinity. Thus $u_L$ has the claimed location.

At $u_L$ the nonempty contribution is one. On $|U|>A/2$ and $|a n/A-1|\ge\delta$ with $0<\delta<1/2$, either the uncovered fraction is at least $\delta/2$, forcing $M\ge c_\delta L$, or (3) forces $M+T\ge c_\delta A$. The log cost in (7) then dominates $O(\epsilon A)$ since $L=o(\beta/\epsilon)$. In fact the upper bound per sector is $\exp(-c'_\delta\beta L)$ for large sizes since $\epsilon L\to\infty$. Summing over $O(A)$ sectors proves concentration of $n/A$ at $1/a$ conditional on nonemptiness. Uniform boundedness of $n/A$ gives (14) by exponential tilting, uniformly on compact subsets. The zeros follow by Rouché on small circles about the simple limiting zeros. No conclusion about pinching at fixed temperature follows from this joint limit.

## 9. Remaining obstruction

Estimate (7) spends a bulk error of order $\epsilon A$. It is dominated by an interface cost of order $\beta L$ on the above tori. For fixed $\beta$ the inequality reverses as $L$ grows. A two-phase contour estimate would need control of the dense-region partition function relative to its **own** bulk pressure with a sufficiently small boundary cost, including free orientations and mismatches. The uniqueness proof on the gas side uses a strict negative volume term and cannot just be continued through the window. The present result supplies neither that boundary comparison nor fixed-temperature coexistence.
