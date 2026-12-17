# Contact restrictions and a certified competitor for the FCC inball problem

Denis Titov · Independent researcher · [PC-1625](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1625)

## 1. Results

Use classical perimeter $P$, counting the entire boundary of one tile. Center its required unit ball at zero. Write
$$
 L=\sqrt2 D_3,\qquad D_3=\{i\in\mathbb Z^3:\textstyle\sum i_j\in2\mathbb Z\},\qquad V=4\sqrt2.
$$
A contact $w$ means that $D$ and $D+w$ have a common **reduced** boundary of positive area $A_w$. Count signed displacements, regardless of how many components one interface has. Work modulo null sets.

**Theorem.** Let $P_L$ denote the infimum over measurable fundamental tiles on $L$ containing the specified ball.

1. A 14-contact piecewise planar tile gives $P_L<16.963649$ and $12\sqrt2-P_L>0.006914$. No tile using only shortest contacts can beat $12\sqrt2$. Every minimizing tile has
$$
 \sum_{|w|>2} (|w|-2) A_w > 0.013828.
$$
2. Every minimizer has all twelve shortest contacts and at least fourteen contacts in total. If it has fourteen, the additional pair must be $\pm 2\sqrt2 e_i$ for **one** coordinate axis. Its four-chamber incidences, specified by their lattice labels up to translation, are exactly the two ordinary tetrahedra and the four tetrahedra cutting the octahedron along that axis. In particular at least six distinct tetrahedral junctions occur per period. Multiplicities or shapes of the interfaces are not prescribed.
   More generally if every contact has length at most $2\sqrt2$, the same lower bound of six tetrahedral junctions per period holds even with multiple diagonal directions.
3. No minimizer preserves the full proper cubic rotation group about its ball center. Among centered minimizers there are at least two distinct rotated copies, and at least three if some such minimizer is inversion invariant.

This gives necessary conditions together with a strict numerical upper bound. The minimal number of contacts compatible with the necessary lower count and an actual improvement over the dodecahedron is fourteen. We do **not** assert that a minimizing tile has only fourteen contacts or that FCC wins among lattices.

[Cesaroni and Novaga](https://arxiv.org/abs/2407.07534), Theorems 3.2, 4.3 and Proposition 5.1, give the existence framework and the qualitative obstruction to the regular dodecahedron. Their discussion following Remark 5.2 already describes Kelvin's axial choice. Our construction gives explicit profiles checked against the balls. The necessity argument below does not assume Kelvin's topology. [Their convex theorem](https://arxiv.org/abs/2610.13975) supplies the benchmark. Existence for fixed $L$ also follows from the fixed-lattice part of the direct method in the first reference. All claims below about minimizers apply to any attaining tile.

## 2. Flux, including unbounded tiles

For any lattice of minimum two and covolume $v$, every finite-perimeter tile has volume $v$ and
$$
 \sum_w A_w=P(D),\qquad 6v\le\sum_w |w| A_w. \tag{1}
$$
Indeed integration over one period shows that the translates give a locally finite **sum of perimeter measures**, with mass $P(D)$ per period. We use the standard structure theorem for Caccioppoli partitions (almost every interface belongs to exactly two reduced boundaries with opposite normals), BV slicing and Gauss–Green. These are background BV facts. For the flux use the metric projection $X_R$ onto the closed radius-$R$ ball. Its divergence is bounded by three and tends pointwise to three. Apply Gauss–Green on $D$ with this bounded Lipschitz field, by cutoff at infinity for fixed $R$. The cutoff error vanishes by finite volume. Pair the pieces for $w$ and $-w$ by translation. With $S_w$ the interface on $D$ and $\nu$ outward,
$$
 2\int_D\mathrm{div} X_R=\sum_w \int_{S_w}
 [X_R(x)-X_R(x-w)]\cdot\nu(x)\,d\mathcal H^2.
$$
The sum at fixed $R$ converges absolutely. Projection is nonexpansive, giving (1) even when its right side is infinite. Thus the excess length weighted by contact area is at least $6v-2P(D)$. For FCC the ordinary Voronoi tile attains $3V$ with just the shortest contacts, by the untruncated identity and its facet normals.

## 3. A deformation with a rational certificate

The octahedral holes are $\sqrt2\,i$ with odd index sum, one per period. Around each take the cube of half-side $a=1/\sqrt2$, and use local coordinates divided by $a$. Cube interiors are disjoint. The six axial labels have coordinates $\pm 2e_j$. They give the old partition by largest absolute coordinate with its sign. Indeed the other possible centers have coordinates twice an odd-sum integer triple. Among triples with all entries of magnitude at most one the only other candidates have three unit entries, which cannot win since the other two absolute coordinates sum to at most two. Larger entries cannot improve, by reducing their magnitude by two.

In the cube put $r=\max(|x|,|y|)$. Give $z>h(r)$ and $z<-h(r)$ to the positive and negative vertical centers. Between them retain the horizontal winner. Use $h=0$ up to $t=0.16$, then interpolate linearly. The following are $10000$ times the knots and heights.

```
r  1600 1900 2200 2600 3100 3700 4400 5200 6100 7100 8200 9100 9600 10000
h     0  492  943 1505 2167 2922 3769 4707 5737 6859 8074 9057 9600 10000
```

Here $0\le h(r)\le r$ and $h(1)=1$. The boundary traces therefore agree almost everywhere with the old ones. Use the same vertical axis throughout and leave everything else unchanged. Equivariance gives translates of a single tile. The vertical labels only expand. A point taken from a horizontal winner lies at squared distance at least $(2-r)^2+h(r)^2$ in cube units from its center. This is at least 2 on the flat part and on every segment. For a segment with integer endpoints $(p,u),(q,v)$ the three Bernstein coefficients of the scaled squared distance are
$$
 (20000-p)^2+u^2,\quad (20000-p)(20000-q)+uv,\quad (20000-q)^2+v^2.
$$
Each is at least $200000000$ (see [Profile.lean](Profile.lean)). This proves inball feasibility including segment interiors.

Count interfaces once in cube units. The central sheet contributes $4t^2$. A segment from $(p,u)$ to $(q,v)$, now **unscaled** in $[0,1]$, contributes
$$
 8(p+q)\sqrt{(q-p)^2+(v-u)^2}+4\sqrt2(q-p)(u+v).
$$
The first term is the two graphs over a square annulus, the second the four vertical diagonal walls of height $2h$. The old graph $h(r)=r$ gives $12\sqrt2$. Since $2a^2=1$, the change in this one cube equals the change in full perimeter per tile. The sum including the center is between $16.963648$ and $16.963649$. For a rational verification, replace each integer square root $\sqrt n$ by the bracket with endpoints $\lfloor\sqrt{10^{32}n}\rfloor/10^{16}$ and this number plus $10^{-16}$, after clearing the coordinate scale. [check.py](check.py) gives the upper fraction $8481824354866683749371/500000000000000000000$ and checks the gain. All original contact types persist (also seen on the unchanged outer graph band), and only the vertical opposite pair is added. This completes part 1 by (1).

## 4. Why the adjacency test applies to measurable minimizers

Use supports of Lebesgue restrictions to the cells as closed representatives. Local changes in any ball of radius less than one that preserve all prescribed balls are admissible when repeated by translations with the corresponding shift of labels. Modified balls are disjoint, each physical point still has one label almost everywhere, and periodicity still identifies the cells as translates. There is no local volume constraint. Thus we have local minimization of interface area, counted once, subject to obstacles.

**Tangencies.** At a contact of two unit balls, no third obstacle is nearby. Let $E$ be the union of all other phases, $m(s)=|E\cap B_s|$ at that point. Then $m(s)=O(s^4)$ by the quadratic gap between the spheres. Reassign $E\cap B_s$ to either main phase. Averaging saves at least $P(E;B_s)/2$ internally and costs at most $m'(s)$ on the sphere for a.e. small $s$. Hence by isoperimetry $c m(s)^{2/3}\le 3m'(s)$. Positivity for every small radius would give $m(s)\ge c' s^3$, a contradiction. Only the two main phases remain on some ball. Both have positive volume there and hence a positive common area by relative isoperimetry. This forces **every** shortest displacement.

**Single obstacles.** In a neighborhood meeting at most one prescribed ball the partition is an ordinary local almost-minimizer, with an additive cost bounded by a constant times the changed volume. Indeed restore the ball $B$ in a trial partition by painting its interior with its required label. If $F$ is the set inside $B$ with a wrong label, the new boundary cost on $\partial B$ is at most the area of its inner trace there. Interfaces already on $\partial B$ are included in the old cost in this comparison. The eliminated interior area is at least $P(F;B)$. Apply Gauss–Green to $x-\mathrm{center}(B)$ on $F$ to bound the trace area by $P(F;B)+3|F|$. This proves the assertion even when the trial has a jump on the sphere. Where the ball is absent no penalty is needed.

We detail the local finiteness step to avoid a boundedness hypothesis. The argument is a local version of [Cesaroni–Novaga, periodic partitions](https://arxiv.org/abs/2212.11545), Lemma 4.4, Proposition 4.5 and Theorem 4.9. Use any point off the tangencies and write $J(r)$ for total interface area in the open centered ball. Filling with one label gives $J(r)\le C r^2$ locally. For almost every radius, coning the traces from the sphere gives
$$
 J(r)\le (r/2)\ell(r)+Cr^3,\qquad \ell(r)\le J'_{\rm ac}(r),
$$
where $\ell$ counts the interface lengths of the trace once by slicing. Thus $J(r)/r^2+C' r$ is nondecreasing for a suitable constant (the singular derivative of $J$ is nonnegative). Its finite limit at zero exists.

Blow up at the point along scales tending to zero. A subsequence converges as partitions in local $L^1$ after relabelling. For clarity, order the labels for each rescaling by decreasing mass with weight $e^{-|x|}$, using arbitrary tie breaks. On a fixed ball the sum of the $2/3$ powers of their volumes is bounded by relative isoperimetry and the local bound on the rescaled perimeter (at most one majority label). Volumes beyond index $j$ are individually $O_R(1/j)$ on that ball, hence have total $O_R(j^{-1/3})$. BV compactness for each label and a diagonal subsequence give the assertion.

The limit is locally minimizing and interface areas converge on almost every centered ball. Indeed one can paste the limit, or a compact perturbation of it, into the rescaled partition on almost every slightly larger sphere, after a subsequence: the sum of trace discrepancies tends to zero there by integration in the radius. The scaled volume penalty tends to zero. Comparison and lower semicontinuity yield convergence for the unperturbed test and minimality for perturbed tests. Empty limit labels can be kept available by merging unused competitors into an existing label, which only lowers cost. The limiting area thus equals $\theta r^2$ at almost every radius, hence at every radius by monotonicity of area and continuity of this expression. The cone and slicing inequalities for this limit must be equalities a.e. Equality in coarea forces the radial direction to be tangent a.e. on the interfaces. Equivalently the radial distributional derivative of each label vanishes off the origin, so the partition is conical.

Proposition 4.5 of the cited periodic-partitions paper gives finitely many nonempty labels for this minimizing cone. If their number is $m$, the other labels thus occupy an arbitrarily small fraction of a ball along the subsequence. For their union the argument at tangencies now gives
$c\,v(s)^{2/3}\le (m+1)v'(s)+C m v(s)$, by averaging over the $m$ retained labels. Absorb the volume term at small radius. If $v(r/2)>0$, integration from $r/2$ to $r$ forces $v(r)\ge c_m r^3$. This excludes all other labels from a smaller ball. We have proved local finiteness everywhere. Periodicity then gives bounded cell supports, since only finitely many labels meet a compact period region.

**Incidences.** At a point off the tangencies the local finite-cluster Taylor theorem applies by the almost-minimality just proved. We use the local plane, Y and tetrahedral models, as in [Leonardi–Maggi](https://arxiv.org/abs/1505.06709), Theorem 1.1 and Sections 2.1–2.4. The argument is local on balls compactly contained in the almost-minimizing region. In particular the complement sectors of the boundary are pairwise adjacent by open sheets. Their labels are distinct because a sheet separating equal labels would have no perimeter there. Consequently at most four labels meet and **every pair** among them is a contact. The two-label conclusion at a tangency already suffices there. At a single obstacle a phase containing a half-space in the blow-up excludes Y and tetrahedral sectors, although only the incidence statement is needed.

## 5. A covering constraint on the contact graph

For every point take the convex hull of its incident **centers**. The union of all these hulls covers space. To prove this let $F_i$ be the closed cell supports and take weights $(\delta-\mathrm{dist}(x,F_i))_+$ normalized to sum one. The weighted mean $f_\delta(x)$ of their centers is continuous and translation equivariant. It is onto, since $f_\delta(x)-x$ is bounded by periodicity and Brouwer's fixed point theorem applies to $x\mapsto y-(f_\delta(x)-x)$ on a large ball. For $0<\delta\le1$ the bound can be taken uniform by local finiteness and periodicity. For fixed $y$, pass to a convergent subsequence of preimages as $\delta\downarrow0$. Only finitely many centers are involved and each with positive limiting weight belongs to a cell containing the limit point. This proves the assertion. In particular full-dimensional hulls must cover a dense subset of every open region, since the lower-dimensional ones are countably many.

Work in $D_3$ coordinates, dividing by $\sqrt2$. The ordinary contact displacements are the twelve roots $(\pm1,\pm1,0)$ and permutations. If there are fourteen contacts they are supplemented by $\pm w$. A full-dimensional hull is a four-clique. With only roots, a four-clique lies in one unit coordinate cube (coordinate spans at most one) and is its tetrahedron of four even corners. Such tetrahedra leave gaps. More explicitly each unit cube is the union of this tetrahedron and the four corner tetrahedra at odd vertices cut off by the planes through the three adjacent even vertices. Together these corners around an odd integer point $o$ form the octahedron $o+\{|x|_1\le1\}$.

In a clique with a long edge, every third vertex must be a common root neighbor of its ends. Using another long edge at an endpoint would require $2w$ to be allowed. Thus $w$ is a difference of roots and, up to signed permutations, is $(2,0,0)$, $(2,1,1)$ or $(2,2,0)$, by inspecting the supports and signs. For $(2,2,0)$ only $(1,1,0)$ is common to $0,w$. For $(2,1,1)$ the two common neighbors $(1,1,0),(1,0,1)$ sum to $w$ and give a flat hull. Neither option can cover open gaps.

For $(2,0,0)$ the common neighbors are $(1,\pm1,0),(1,0,\pm1)$. The fourth vertex must be consecutive to the third on this square, since its opposite would require another long direction. These are exactly the four tetrahedra splitting the octahedron around the selected diagonal. The interiors in this tessellation are disjoint. The covering constraint requires every such type and every old tetrahedron to occur. A flat four-clique is also impossible in this case by the same list. There are two unit cubes and one odd point per period. This proves part 2, including the six junction orbits as a lower bound.

For the extension with cutoff $2\sqrt2$, the only possible extra vectors in index units are the six signed axial vectors of length two. In a four-clique containing $0,(2,0,0)$ neither other vertex can be axial relative to either end, by distances. The common root neighbors are as above. Opposite choices on the square now become possible but are coplanar with the long edge. Consecutive choices again give tetrahedra of volume $1/3$ in index units, as do all-root tetrahedra (absolute determinant two). Project the covering to the flat period torus of volume two in index units. Each full hull orbit covers at most $1/3$ in volume, so at least six full hull orbits occur, each at a four-chamber junction. [stress.py](stress.py) checks the integer enumeration independently, including the 18-vector graph.

## 6. Symmetry

Suppose the centered tile were invariant modulo null sets under all proper signed permutations. At the free octahedral hole $\sqrt2 e_1$, every such rotation about the hole preserves the partition with its center labels transformed accordingly, since the translation correction belongs to $L$. The incident set is nonempty with at most four labels. No center is the hole. The orbit of a nonzero vector under this group has at least six elements (at most four rotations fix a directed axis), a contradiction. Distinct centered images are also distinct partitions with prescribed labels, by the inballs.

If inversion about zero preserves a minimizer, inversion about the hole preserves its partition. There can be no single incident label fixed by it. The Y model has three labels, and the tetrahedral cone cannot be inversion invariant since its four singular rays have no opposite pairs. Thus there are two opposite labels at the hole. Their unoriented line has at least three images under proper cubic rotations by the same orbit count. Distinct images give distinct centered minimizers. This proves part 3. No uniqueness up to rotations is inferred.
