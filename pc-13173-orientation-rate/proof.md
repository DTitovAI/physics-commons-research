# Exact exponential rates for both rare orientations beyond the arctic circle in fully symmetric lozenge tilings

## 1. Statement and scope

Let $N=2n$. Sample uniformly among lozenge tilings of the regular side-$N$ lattice hexagon fixed by the full order-twelve dihedral group. A local orientation is that of the tile covering a specified elementary triangle.

**Theorem.** At any sequence of triangles tending, in side-one coordinates, to an interior point off the symmetry axes and off the incircle, the following limits hold.

* Outside the incircle, the orientation of the corner facet has probability tending to one. In fact, on any compact subset of this open frozen region all the indicated tiles are simultaneously of their facet orientations with high probability.
* Inside the incircle each orientation has a positive limiting probability, equal to the corresponding slope proportion in the ordinary hexagon.

**Quantitative strengthening.** In an open frozen corner, for either of the two other orientations of the tile covering a given triangle we obtain
$
 \Pr(\text{specified rare orientation})=\exp\{-n R(S,X)+o(n)\}
$
with the **same strictly positive rate** for both. Sections 5–8 give its explicit two-tangent formula. This also covers the corner bisector in the strict frozen region, and gives a one-sided boundary case there. The rate vanishes as the $3/2$ power of the inward coordinate gap to the curve, with an explicit coefficient. This latter assertion takes the macroscopic limit first.

[Qingyun Qian's #2930](https://github.com/OpenRSI-Foundation/physics-commons/issues/2930) already proposes the qualitative circle, compact freezing and joint liquid limits. We claim the quantitative defect law as our contribution. The proof below is self-contained up to the specified inputs and does not need a fluctuation theorem or a separate ordinary-tiling freezing theorem.

In particular the boundary in the bulk sense of [PC-13173](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13173) is the circle of radius $\sqrt3/2$. We make no assertion about liquid statistics on the axes, edge fluctuations or the convergence rate at the curve.

The prediction is discussed by [Pak, after (3.2)](https://arxiv.org/abs/1803.06636) and stated in [Ayyer and Chhita, Conjecture 3.5](https://arxiv.org/abs/2012.12623) in sector coordinates. [Di Francesco and Reshetikhin, Section 5.2.4](https://arxiv.org/abs/0908.1630) already give a symmetry argument and limiting path-density formulas. [Ayyer, Chhita and Johansson, Figure 8 and Theorem 3.10](https://arxiv.org/abs/2109.02422) control a free-boundary statistic. [Akyazi's workshop abstract, p. 2](https://sfbrandom.univie.ac.at/fileadmin/user_upload/p_randomdiscrete/Abstracts_fin3.2.2026.pdf#page=2) announces work with Berestycki and Chhita on a limit shape. We make no claim of priority for the shape. Our aim is a proof of the single-triangle assertions, including a separate argument excluding a sparse exceptional path in a frozen region.

## 2. The whole height profile

Use the standard box projection of an order ideal in $[N]^3$ onto the plane perpendicular to $(1,1,1)$, normalized so that the coordinate unit vectors project to unit vectors $e_1,e_2,e_3$ at $120^\circ$. Here $[N]=\{1,\ldots,N\}$ and cell $i$ in a coordinate occupies $[i-1,i]$. The interface is the stepped surface of the ideal, including the exposed walls of the box where appropriate. It meets each projection fiber at one point. Its three kinds of unit faces project to lozenges. Conversely a tiling lifts uniquely with the prescribed box boundary, by integrating the edge increments. We use any one lift coordinate for height, with linear interpolation. Other standard heights differ by a fixed nonzero multiplicative factor and an affine function of position. Use units of $n$ for both height and planar coordinates until the last rescaling.

Write $H_*$ for the limit profile of the **ordinary** uniformly tiled hexagon. We use [Cohn, Larsen and Propp, Theorems 1.1 and 1.2](https://arxiv.org/abs/math/9801059), including the exponential estimate in Theorem 1.2. In this regular case their inscribed ellipse is the incircle. Inside, all three slope proportions are strictly positive and smooth. Outside, the profile agrees with the corresponding flat box face, since the slope is the single-orientation slope there and the boundary values pin its level. These statements follow by using the density and directional derivative formulas in the three rotated coordinates. For each fixed $\epsilon>0$ the probability of sup height error above $\epsilon$ after scaling is at most $\exp(-c_\epsilon n^2)$ for large $n$. We use their macroscopic formulas here, without inferring local probabilities from averaged densities.

Let $M_N$ count ordinary tilings and $T_n$ fully symmetric ones. MacMahon's product (also in Cohn–Larsen–Propp) and the symmetric enumeration in Pak (3.2) give
$$
 M_N=\prod_{i,j=1}^N\frac{i+j+N-1}{i+j-1},
 \qquad T_n=\prod_{i=0}^{n-1}\frac{(3i+1)!}{(n+i)!}.
$$
Thus $\log M_{2n}=12\log T_n+o(n^2)$. Indeed, the ordinary coefficient per $N^2$ is the integral of $\log((1+u+v)/(u+v))$ on the unit square, equal to $\tfrac92\log3-6\log2$. The logarithmic singularity is integrable, with $O(k)$ lattice points on the $k$th diagonal. Stirling's formula gives the symmetric coefficient per $n^2$ as the integral of $3u\log(3u)-(1+u)\log(1+u)$ from zero to one, equal to $\tfrac32\log3-2\log2$.

Fix the tiles meeting strips of fixed width, say ten lattice units, along the six axes. There are at most $\exp(O(n))$ records, as only $O(n)$ triangles are involved. In a record realized by a symmetric tiling the remaining regions in the twelve sectors are congruent, and no unfixed tile connects them. Each completion of one sector extends uniquely to a symmetric tiling by group action. One may also use arbitrary independent completions in the twelve sectors to obtain an ordinary tiling. This is a counting statement, with no probabilistic independence assumption on the symmetric sample.

The height in any one sector is unaffected by the other eleven completions. Along the axis strips the increments are fixed on a connected mesh reaching the outer boundary. From an interior vertex one can follow lattice edges to that mesh or the outer boundary without visiting any other free sector. Equivalently, differences of anchored heights vanish throughout the strips and are determined by local increments on each remaining component.

If $B$ symmetric tilings have sup error above $\epsilon$, choose a common strip record and a common sector containing a bad vertex for at least $b\ge B/(12\exp(O(n)))$ of them. Linear interpolation permits testing at vertices. A bad strip vertex can be assigned to an adjacent sector. The chosen tilings give $b$ distinct completions in that sector. Use any of these there and any corresponding images independently in the other sectors. All $b^{12}$ ordinary tilings so obtained are bad in the chosen sector. Consequently
$$
 B\le 12\exp(O(n))\big(M_{2n}e^{-c_\epsilon n^2}\big)^{1/12}.
$$
Dividing by $T_n$ proves uniform convergence in probability to $H_*$ for the symmetric model, with an area-order exponential tail for each fixed tolerance.

## 3. Inside the circle

We spell out the local step because fixing symmetry does not preserve the ordinary Gibbs property in a neighborhood meeting a mirror. Work in the lattice coordinates of [Aggarwal](https://arxiv.org/abs/1907.09991), Sections 1.2 and 3.5. In coordinates $(u,v)=(x-z,y-z)$ of the box projection, height $-z$ up to a constant has increments zero or one in the directions $(1,0),(0,1),(1,1)$. Its three possible face gradients are $(1,0),(0,1),(0,0)$. The two components of the limiting gradient and one minus their sum are the three slope proportions.

Center an induced lattice disk at the edge midpoint's nearby lattice vertex for the event of a specified orientation. The radius $R_n$ is an integer in Aggarwal's coordinates. Take $R_n\to\infty$, $R_n/n\to0$ so slowly in relative shrinkage that the unscaled sup error from Section 2 is $o_{\mathbb P}(R_n)$. Such a deterministic choice follows by taking a sequence of error tolerances tending to zero sufficiently slowly and using the square roots of those tolerances for the relative radii, bounded below by $n^{-1/2}$. The twelve images of the disk, including a one-step buffer, are disjoint for large $n$.

Condition on the heights outside the interiors of all twelve disks, including their boundary vertices (those with a neighbor outside). In a representative disk the conditional law is uniform on the height functions with this boundary in Aggarwal's Definition 2.2. Indeed, the height constraints are nearest-neighbor constraints, so every interior extension glues to the outside. Applying the group to the lifted surface copies the modification uniquely to the eleven other disks. The group acts by coordinate permutations and by simultaneous complement-reflection, hence preserves the fixed boundary data across images. The inverse is restriction. This gives exactly the **free tiling with prescribed boundary heights** in Assumption 3.5. It avoids any need to treat a polygon with deleted boundary triangles as an induced subgraph.

Center heights by an additive constant fixed by the conditioning, and divide space and height by $R_n$. At a limiting liquid point with slope $(s,t)$, the boundary converges uniformly in probability, up to this constant, to the affine function of slope $(s,t)$. This follows from the sup estimate and smoothness of $H_*$ nearby. For the continuum boundary in Assumption 3.5 one can interpolate on the lattice faces and in the thin remaining rim use a fixed compatible exterior extension. Indeed, one completion of the exterior data exists, and on triangles touching the outside, the needed vertices of the disk are boundary vertices. The interpolant is admissible and 1-Lipschitz. The rim has bounded width in lattice units.

The affine function maximizes entropy for its own boundary by concavity of the surface tension and the fixed mean gradient (integration by parts). Proposition 2.13 of Aggarwal, comparing the two boundary data on the unit disk, now gives convergence of the maximizing gradient uniformly on the concentric quarter disk to $(s,t)$ in probability. Choose one sufficiently small fixed positive interior margin, using $s,t,1-s-t>0$. With high probability Assumption 3.5 holds at the center with this margin. Theorem 3.15 with $k=1$ gives the type-1 probability there up to a uniform $o(1)$ error. The diagonal kernel in Definition 1.3 equals the first slope component, since the contour integral is that of $dz/(2\pi i z)$ between conjugate points with upper argument $\pi s$. Averaging the bounded conditional probabilities proves convergence to $s$. For each of the other orientations choose the corresponding rotated lattice chart and disk, which is allowed because the query is in the bulk. This gives all three positive limiting proportions.

## 4. An exact encoding near a frozen corner

Under the box correspondence, invariance under coordinate permutations and self-complementarity are exactly the full symmetry condition (see Pak, Section 3). The projections of coordinate permutations generate a group of order six. Taking the complementary ideal after reversing the box gives the half-turn, generating the other six symmetries.

Work with sorted triples $i\le j\le k$ of cell indices. Membership is decreasing in the sense of an order ideal for coordinatewise order on sorted triples, since sorting preserves this order. The reflected sorted triple is
$$
 c(i,j,k)=(N+1-k,N+1-j,N+1-i).
$$
Exactly one of the two is occupied. Keep the lower half $j\le n$. If $i+k\le N+1$, the triple lies below its reflection and is forced occupied. The remaining variables are precisely
$$
 t=N+1-k<i\le j\le n.
$$
An arbitrary choice preserving the ideal property in the lower half and including the forced triples extends by complementation. Indeed, the upper half then obeys the ideal property by reversal. A cross violation would require two absent lower triples $u,v$ with $u\le c(v)$. This gives $i_u+k_v\le N+1$ and $i_v+k_u\le N+1$, incompatible with both $i_u+k_u$ and $i_v+k_v$ being strictly larger.

For $1\le t\le n$ take the slice of height index $N+1-t$ above the first $n$ rows and columns. It is a symmetric Ferrers diagram. On the diagonal $y-x=n-s$ define
$$
 f_t(s)=\max\big(\{0\}\cup\{x:1\le x\le s,\ (x,x+n-s,N+1-t)\text{ occupied}\}\big)
 \qquad(0\le s\le n).
$$
For $s\le t$ it equals $s$. Each step in $s$ is zero or one, since decreasing $y$ preserves occupancy and decreasing $x$ moves to the preceding diagonal. Conversely these step bounds make each slice a downset by exactly those two coordinate decreases and symmetry on the diagonal. Increasing $t$ only increases $f_t$. These conditions suffice for the full lower-half ideal by nesting the slices and filling the forced cells. Thus
$$
 h_t(s)=f_t(s)+t,\qquad t\le s\le n
$$
are strictly ordered up-steps-or-holds walks, starting at time $t$ at $2t$, with free endpoints at time $n$. At each new start earlier walks are automatically strictly below it. Conversely strictness gives weak ordering of the $f_t$ by integrality. The bijection gives the uniform law on these arrays.

## 5. The upper obstacle and exact deletion

Use the corner at the projection of $(0,0,N)$. In the adjacent twelfth with $x\le y$, write a projected point as that of $(x,y,N)$. The triangle has vertices in these coordinates $(0,0),(0,n),(N,N)$. Put $S=1-(y-x)/n$ and $X=x/n$. The squared radius from the hexagon center is $N^2-N(x+y)+x^2-xy+y^2$. Subtracting the squared inradius $3N^2/4$ and dividing by $n^2$ gives
$$
 X^2-(3+S)X+S^2.
$$
For $0\le S\le1$ the physical range is $0\le X\le2S$. The smaller root
$$
 F(S)=\tfrac12\big(3+S-\sqrt{9+6S-3S^2}\big)
$$
separates the frozen portion $X<F(S)$ from the liquid. The larger root exceeds $2S$. We have $F(0)=F'(0)=0$, $F(1)=2-\sqrt3$, $F'(1)=1/2$, and $F''(S)=18/(9+6S-3S^2)^{3/2}>0$. In particular $F(S)\le S/2$. The exterior lies over the square used in Section 4 and the limiting surface there has $z=N$ in unscaled units.

Write $f=f_1$ and $u_n(t)=f(nt)/n$ using linear interpolation. Every such path lies in the compact set $\mathcal L$ of nondecreasing 1-Lipschitz functions on $[0,1]$ starting at zero. For each fixed $\epsilon>0$,
$$
 \Pr\{\exists t:\ u_n(t)>F(t)+\epsilon\}\le e^{-c_\epsilon n^2}. \tag{1}
$$
Indeed a violation, with half the margin after rounding, gives an occupied top cube with indices $x=f(s), y=x+n-s$ projecting at its exposed top face strictly inside the liquid disk. In the compact set $F(S)+\epsilon/3\le X\le S$ the limiting $z$-coordinate is uniformly below the top. It is strictly below since an interior maximum at the top would have zero gradient of $-z$, impossible in the liquid. Use the face center to absorb lattice offsets. Section 2 gives (1).

Deleting the first path gives precisely the rows
$$
 \widetilde f_t(s)=f_{t+1}(s+1)-1,\quad 1\le t\le n-1,\quad 0\le s\le n-1
$$
of a tiling of size $n-1$. Conversely the shifted rows and the forced values at time zero have a completion by any $f$ starting with $f(0)=0,f(1)=1$, with steps zero or one, satisfying
$$
 f(s)\le 1+\widetilde f_1(s-1),\qquad 1\le s\le n.
$$
For example the path constant at one after its first step always works. Thus counting joint choices, for every event $D$ on the first row,
$$
 \Pr_n(D)=\frac{T_{n-1}}{T_n}\,
 \mathbb E_{n-1}\#\{\text{compatible insertions in }D\}. \tag{2}
$$
The expectation is under the uniform **smaller** ensemble. No uniformity is assumed for the pushforward by deletion. The exact product gives
$$
 T_n/T_{n-1}=\frac{(3n-2)!(n-1)!}{(2n-1)!(2n-2)!},
 \qquad \frac1n\log(T_n/T_{n-1})\longrightarrow A=\log(27/16).
$$
Using only the leading area asymptotic in Section 2 would not justify this last limit.

## 6. Path entropy and the contact calculation

Write $h(p)=-p\log p-(1-p)\log(1-p)$ with $h(0)=h(1)=0$, and $J(g)=\int_0^1 h(g'(t))\,dt$. If a sequence of sets of admissible first paths has all subsequential limits in a closed $D\subset\mathcal L$, its count has upper exponential rate at most $\max_D J$, using $n^{-1}\log$ and the value $-\infty$ for the empty case. To verify this, fix a dyadic mesh and group by the path values at its rounded times. There are polynomially many lists and each gives at most the product of the step-count binomials over the mesh. The log binomial over an interval of length $k$ with $l$ rises is $k h(l/k)+O(\log(n+1))$, uniformly. Take a convergent subsequence of paths for maximal lists to bound the rate by the maximum of the mesh entropy on $D$. These continuous mesh entropies decrease under refinement by concavity, and converge pointwise to $J$ by differentiation and bounded convergence. Their maxima decrease to $\max_D J$ by compactness (take a convergent subsequence of maximizers and compare at every fixed coarser mesh). In particular $J$ is upper semicontinuous. The same compactness argument permits decreasing closed tolerance bands after an upper rate bound.

We show that $F$ uniquely maximizes $J$ among $g\le F$ in $\mathcal L$, and that $J(F)=A$. Concavity gives
$$
 J(g)-J(F)\le\int_0^1 h'(F')(g-F)'\,dt\le0.
$$
Indeed $h'(F')$ decreases to zero, and integration by parts pairs its negative differential with the nonpositive $g-F$. At zero the boundary term vanishes since the derivative weight grows only logarithmically and the paths vanish at least linearly in the sense $|g(t)|+|F(t)|=O(t)$. Strict concavity makes equality unique. For the integral use $z=1-2F'(t)$, so $1-t=2z/\sqrt{3+z^2}$. Two integrations by parts give
$$
 J(F)=\int_0^1\frac{6 h((1-z)/2)}{(3+z^2)^{3/2}}\,dz
 =\int_0^1\frac{2z\,\operatorname{atanh} z}{\sqrt{3+z^2}}\,dz
 =\int_0^1\frac{2}{2+\sqrt{3+z^2}}\,dz.
$$
In the second integration take primitive $2\sqrt{3+z^2}-4$ to kill the boundary term at one. Substituting $z=\sqrt3\sinh y$ and then $w=\tanh(y/2)$ gives $2\log\sqrt3-8\operatorname{atanh}((2-\sqrt3)^2)=\log(27/16)$.

Consequently $u_n\to F$ uniformly with fixed-tolerance failure probability at most $e^{-c n}$ for large $n$. In fact (1) permits restriction to $g\le F+\epsilon$, and (2) bounds the expected count by the unrestricted number obeying this constraint and the prescribed deviation. For deviations of fixed positive size the maximum entropy stays strictly below $A$ for all sufficiently small $\epsilon$, by uniqueness and compactness. In particular the insertion wall in (2), under the smaller uniform ensemble and divided by $n$, converges uniformly to $F$ in probability. This conclusion was obtained before any use of a typical wall in a lower bound.

## 7. The cost of a dip

Fix $0<S\le1$ and $0<X<F(S)$. Put $p=F'$ and write $L_a(t)=F(a)+p(a)(t-a)$. The maximizer $G$ under $g\le F,\ g(S)\le X$ is explicit.

* There is a unique $a\in(0,S)$ with $L_a(S)=X$. Follow $F$ to $a$ and $L_a$ from $a$ to $S$.
* If $S<1$ and $L_1(S)\le X$, take $b\in(S,1]$ with $L_b(S)=X$, follow $L_b$ from $S$ to $b$, then $F$ to one.
* Otherwise put $b=1$ and follow the line from $(S,X)$ of slope $1/2$ to the end. This includes the empty terminal segment for $S=1$.

Indeed $\partial_a L_a(S)=F''(a)(S-a)$ gives existence and uniqueness in the indicated ranges. The free terminal line lies below the tangent at one when used. All segments have admissible slopes. The same integration-by-parts proof applies to $h'(G')$: its negative differential is supported on contacts with $F$ and the possible atom at $S$. At the end the weight is zero unless $S=1$, when the boundary contribution is nonpositive by the endpoint constraint. This proves optimality and uniqueness. Define
$$
 R(S,X)=A-J(G)=\int_a^b h(p(t))\,dt -
 (S-a)h(p(a))-(b-S)h(p(b))>0. \tag{3}
$$
Strict positivity follows from the unique unconstrained optimum. For the free line $p(b)=p(1)=1/2$.

If $s/n\to S,\ x/n\to X$, equations (1), (2) and the entropy count prove
$$
 \limsup_{n\to\infty}\frac1n\log\Pr\{f(s)<x\}\le-R(S,X). \tag{4}
$$
Apply the count with $u_n\le F+\epsilon$ and the dip constraint, and let $\epsilon$ decrease after taking the upper limit. Any limit path has value at most $X$ at $S$. This also bounds defects from above, since an occupied $(x,y,N)$ exposes the full top square at indices $x,y=x+n-s$.

## 8. Matching lower bound for each tile orientation

In top-plane coordinates the projected top square $[x-1,x]\times[y-1,y]$ consists of two lattice triangles separated by the diagonal from southwest to northeast. Take $x\le y$ by reflection, put $s=n+x-y$, and suppose $s/n\to S,\ x/n\to X$ as above. The square is in the range of Section 4 for large $n$. Consider the following two prescriptions for the top path:
$$
\begin{array}{c|ccc}
 & f(s-1)& f(s)&f(s+1)\\ \hline
 \mathrm{I} & x-1& x-1& x\\
 \mathrm{II}& x-2& x-1& x-1
\end{array} \tag{5}
$$
Omit the last column if $s=n$. In both cases the top cube at $(x,y)$ is absent and that at $(x-1,y-1)$ is present. In I, both $(x-1,y)$ and $(x,y-1)$ are present. In II both are absent. This follows from their thresholds on the adjacent diagonals, or by reflection when $x=y$.

In I the exposed vertical faces of the two neighbors cover respectively the northwest and southeast triangles in the square. In II the two exposed vertical faces of $(x-1,y-1)$ cover the triangles with the two orientations exchanged. To check the placement, a unit drop from $z=N$ projects to a displacement $(1,1)$ in the top plane. In I the face at constant first coordinate sweeps the west edge by this vector. In II the face at constant second coordinate sweeps the segment from $(x-2,y-1)$ to $(x-1,y-1)$ by the same vector. Both cover the northwest triangle, and exchange of the coordinates gives the southeast statements. Thus for either specified triangle each rare orientation is forced by one of (5).

Each prescription has lower log probability per $n$ at least $J(G)-A$. Here are details ensuring the exact contact steps do not cost a positive rate. For small fixed $\lambda>0$ take
$$
 g(t)=\max(0,G(t)-\lambda|t-S|).
$$
It is zero on an initial interval ending at some $t_0\in(0,S)$, equals $X$ at $S$, and lies strictly below $F$ for every $t>0$. Choose $\lambda$ so the positive part after $t_0$ has slopes in a compact subinterval of $(0,1)$ on each side of $S$ (on the right the initial slope of $G$ is positive if there is a right side). Then $J(g)\to J(G)$ by bounded convergence.

Under the smaller ensemble of (2), with probability tending to one the scaled wall lies above $g$ by a **uniform positive margin** on $[t_0/2,1]$, since $F-g$ has positive minimum there. Keep $f=1$ after the initial rise until time $\lfloor nt_0\rfloor$. This is always feasible. Choose a sufficiently fine fixed mesh of $[t_0,1]$ including $S$ with mesh width smaller than a quarter of the margin. At ordinary mesh nodes prescribe the nearest integers to $ng$ at rounded times. Use the value one at the first node and replace the node at $S$ by the microscopic steps in (5) at the actual $s$. If $S=1$ and $s<n$, finish after these steps with holds, losing only $o(n)$ time. All blocks of positive limiting length admit their prescribed endpoints for large $n$ by the strict slope margins and the $o(n)$ perturbations. Every filling between these mesh nodes stays below the wall: both the interpolant and the walk vary by at most the width of a block in scaled units, with $o(1)$ extra at its ends. This uses a fixed positive slack, independent of $n$.

The product of the binomial counts on these blocks has limiting log per $n$ equal to the mesh entropy of $g$ on its positive part, at least $J(g)$ by concavity. Hence (2) gives the lower rate $J(g)-A$. Send $\lambda$ down to zero. Together with (4) this proves the asserted rate separately for **each** rare orientation. The argument applies also along either subsequence of lattice triangle types and on the bisector $S=1$. Uniform convergence of $u_n$ with exponential tails, proved in Section 6, gives simultaneous freezing on any compact subset of an open corner by the positive separation from $F$ and the top-square covering. Rotate and reflect to cover the other corners.

## 9. Approach to the arctic curve

For fixed $0<S<1$ and $X=F(S)-d$ with $d\downarrow0$ both contact points are interior. Taylor expansion of the tangent equation gives
$$
 S-a,\ b-S\ \sim\sqrt{2d/F''(S)}.
$$
Differentiating $J(G)$ with respect to $X$ in (3) and using the two tangent equations gives $h'(p(a))-h'(p(b))$. Since $-h''(p)=1/[p(1-p)]$, the derivative of $R(S,F(S)-d)$ with respect to $d$ is asymptotic to $2\sqrt{2F''(S)d}/(p(S)(1-p(S)))$. Integrating from zero yields
$$
 R(S,F(S)-d)\sim\frac{4\sqrt{2F''(S)}}{3p(S)(1-p(S))}\ d^{3/2}.
$$
At $S=1$ the coefficient is half the displayed one evaluated there: only the left contact moves and $h'(1/2)=0$. These are asymptotics of the macroscopic rate, with no interchange of the $d$ and $n$ limits. Together with Section 3 this completes the proof.
