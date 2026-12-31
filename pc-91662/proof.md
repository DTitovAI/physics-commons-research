# The two Cheeger cells of a square, limiting second modes and boundary angles

Denis Titov · [PC-91662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91662) · partial result

## 1. Statements and scope

Let $Q=(0,1)^2$, let $P$ mean **full** Euclidean perimeter including portions on $\partial Q$, and define
$$
 h_2(Q)=\inf_{E,F\subset Q}\max\{P(E)/|E|,P(F)/|F|\}
$$
over positive-area, essentially disjoint sets of finite perimeter. Write
$$
 h=3+\sqrt{1+2\pi},\qquad r=1/h.
$$
Round a half-square rectangle by taking its closed inner rectangle at distance $r$ from its sides and adding a disk of radius $r$ by Minkowski addition. Denote the interiors of the two rounded halves by $S_1,S_2$. Boundaries in measure identities are immaterial.

**Theorem A.** $h_2(Q)=h$. Up to null sets, symmetries and ordering, the only minimizing pair is $(S_1,S_2)$. This allows arbitrary competitors, without a convexity or regularity assumption.

**Theorem B.** As $p\downarrow1$, $\lambda_2(p)\to h$. For every sequence of second eigenfunctions, up to symmetries and exchanging signs, the separately normalized densities
$$
 v_p^\pm=\frac{(u_p^\pm)^p}{\int_Q (u_p^\pm)^p},\qquad u^\pm=\max(\pm u,0)
$$
converge strictly in $BV(\mathbb R^2)$ after zero extension to $\mathbf1_{S_i}/|S_i|$, respectively. Here strict convergence means $L^1$ convergence and convergence of total variations. Every compact subset of either open rounded half eventually has the corresponding strict sign. With vertical division the interior zeros therefore converge locally to the midline in the band $r<y<1-r$.

**Theorem C.** For every finite $p>1$, a straight chord which is the interior zero set of a second eigenfunction must be a midline or diagonal. More generally a single separating ray in the tangent limit at a boundary endpoint must bisect the interior angle, as specified in §6. For $1<p\le201/200$ only midlines remain among straight chords. For $p\ge15$ only diagonals remain among straight chords. Quantitative crossing tests in §7 apply even to curved interfaces.

[Kawohl, §5(b)](https://www.mi.uni-koeln.de/mi/Forschung/Kawohl/kawohl/variationsPLap.pdf) asks for the full classification. [Fernández Bonder, Pinasco and Salort, Corollary 5.16](https://arxiv.org/abs/2612.42823v1) prove it near $p=2$. [Parini, Theorem 2.36](https://kups.ub.uni-koeln.de/2947/1/Doktorarbeit-Parini.pdf) excludes a diagonal near $p=1$. The relation between spectral partition limits and higher Cheeger constants is known, see [Bobkov and Parini, Theorem 5.4](https://arxiv.org/abs/1706.07282). Our main point at the lower endpoint is the sharp geometric minimization **with all equality cases**. We include the passage to eigenfunctions. The finite-$p$ argument uses local sector barriers. We have not proved straightness in general, or ruled out the incorrect symmetry type over the entire intermediate range.

## 2. Two separated cores

Set
$$
 \tau=\frac r{1-2r},\qquad a=\pi\tau^2=\tfrac12-\tau.
$$
In particular $0.270<\tau<0.271$ and $0.229<a<0.230$.

**Separation lemma.** Two compact subsets of the closed unit square of areas at least $a$ at mutual Euclidean distance at least $2\tau$ must be two opposite closed strips of width $a$.

First compress parallel to the first axis, moving horizontal fibers of one set to the left and those of the other to the right, without changing their lengths. Keep a nonempty fiber of zero length as an endpoint. These are compact sets by upper semicontinuity of the fiber lengths on their compact projections (use outer regularity and compactness). If the transverse coordinates differ by $b<2\tau$, the original two nonempty fibers have gap at least $d=\sqrt{4\tau^2-b^2}$. Their lengths sum to at most $1-d$, since a closest pair cuts out an empty interval of length at least $d$. Hence compression preserves the distance lower bound. Compress vertically in opposite directions next. This produces a compact down-set $A$ and an opposite up-set. Indeed the vertical fibers of the first horizontally compressed set are nested as the first coordinate increases, and the reverse holds for the other set.

We claim that for any such down-set of area at least $a$, its relative open $\tau$-neighborhood has area at least $1/2$, strictly unless the set is a strip. Let $m(t)$ be the area of the relative $t$-neighborhood, with $m(0)=|A|$. By coarea for the distance function, whose gradient has norm one almost everywhere off $A$, $m$ is absolutely continuous with derivative the interior level length almost everywhere. The relative neighborhoods are down-sets. It suffices to consider $m(\tau)\le1/2$. After swapping axes let $M$ be the larger of the two projection lengths, along the horizontal axis. Put $u=1-M$.

For $0<t<u$ the neighborhood reaches neither far side. Its interior front is a monotone path from the vertical axis to the horizontal axis at width $w=M+t$. The decreasing graph includes any vertical pieces. This follows also by intersecting the relative neighborhood with horizontal and vertical lines, each intersection being an initial interval. The length is at least the relative perimeter. Reflection in both axes and the isoperimetric inequality give
$$
 m'(t)\ge\sqrt{\pi m(t)}.
$$
If $u\ge\tau$ this implies $m(\tau)\ge(\sqrt a+\sqrt\pi\,\tau/2)^2>1/2$.

Suppose $0<u<\tau$. Before time $u$ we have $m'(t)\ge w>0.72$. Integrating the unit covector $(\sqrt{1-x^2},-x)$ along the front in order of increasing $x$ gives the sharper estimate
$$
 m'(t)\ge\int_0^w\sqrt{1-x^2}\,dx+m(t)
 \ge\pi/4-\frac{2\sqrt2}{3}(u-t)^{3/2}+a+0.72t. \tag{1}
$$
Here $-\int x\,dy$ is the area by integration by parts. The omitted cap is bounded by integrating $\sqrt{2(1-x)}$. Thus
$$
 m(u)\ge a+(a+\pi/4)u+
 \left(0.36-\tfrac{4\sqrt2}{15}\sqrt u\right)u^2>a+u.
$$
For $t>u$ the front joins opposite sides as long as only one projection has reached full length. Its length is at least 1. When both projections have reached full length, the complement lies in a corner away from both initial sides, so reflection of the complement gives $m'(t)\ge\sqrt{\pi(1-m(t))}>1$. These statements concern almost every $t$ and omit the isolated times of first contact. We obtain $m(\tau)>a+\tau=1/2$ again.

The remaining case $u=0$ gives $m(\tau)\ge1/2$, with equality requiring $m(0)=a$ and length 1 almost everywhere in time. The crossing path must then be a straight segment perpendicular to the two sides. Taking $t\downarrow0$ shows $A$ is a strip. Compactness and the neighborhood condition exclude any additional points off the closed strip.

The two open neighborhoods are disjoint, so the compressed sets are opposite strips. We detail the equality issue in undoing a compression. If the strips have full or empty fibers in the last compression direction almost everywhere, the original fibers are forced up to null sets. Otherwise almost every pair at the same transverse coordinate has lengths $a,a$ and gap $1-2a$. Equality in the empty interval argument forces opposite endpoint intervals up to null sets. Their orientation cannot change between two such coordinates less than $2\tau$ apart, since oppositely assigned fibers would overlap in projection. A chain through the full-measure set fixes the orientation. In either case compactness gives both full closed strips and the distance condition excludes extra points. Apply the same argument to the first compression. This proves the lemma.

## 3. Applying the separation lemma to general sets

The two rounded halves have ratio $h$, by the area and perimeter formula for the sum of a rectangle and a disk and
$$
 (1/2-2r)(1-2r)=\pi r^2.
$$
Suppose now both ratios are at most $h$. Approximate the two sets simultaneously in area and perimeter by disjoint smooth open sets compactly contained in $Q$. To see this, shrink both slightly about the center and mollify the indicators with the same nonnegative kernel of sufficiently small support. Their sum stays at most one. Choose regular levels above $1/2$ in each. Indeed along the shrinking and smoothing sequence the level sets converge in measure for each fixed level strictly between zero and one. Lower semicontinuity and coarea, with the variation upper bound by convolution, give convergence of the perimeters in $L^1$ of the level variable (the negative parts of deviations tend to zero by dominated convergence). A subsequence and Sard's theorem give the desired levels. Choose $h_j\downarrow h$, $h_j<5.72$, bounding both approximating ratios and put $r_j=1/h_j$.

In each approximant select a connected component with ratio at most $h_j$. Its area is at least $4\pi/h_j^2>0.38$ by isoperimetry. Fill its holes. The two filled regions are still disjoint. Indeed disjoint smooth components could give overlapping fills only by nesting. The enclosing component would then have outer boundary enclosing area above $0.76$ and inner boundary enclosing area above $0.38$. Their combined length exceeds $5.72(1-0.38)$, which is impossible. Call the resulting smooth simply connected regions $U_{ij}$, $i=1,2$.

For such a region $U$, its inner core of points at boundary distance at least $s$ satisfies
$$
 |U_{-s}|\ge |U|-sP(U)+\pi s^2 \tag{2}
$$
up to the inradius. This follows by coarea and Hartman's inner parallel length inequality, quoted as [(1.2) here](https://arxiv.org/abs/2311.18413). The inradius is strictly greater than $r_j$ when $P(U)/|U|\le h_j$: otherwise (2) at the inradius contradicts the zero area of the last level (distance has unit gradient a.e.). The compact cores at $r_j$ have areas at least
$$
 \pi r_j^2 + |U_{ij}|-r_jP(U_{ij})\ge\pi r_j^2.
$$
They are separated by at least $2r_j$ inside $[r_j,1-r_j]^2$. Take a simultaneous Hausdorff limit along a subsequence. Areas can jump up but cannot jump down, by outer regularity. Divide lengths by $1-2r$ after translation. The separation lemma forces precisely the two strips, of area $a$ in scaled coordinates. In the original square these are the inner rectangles of the two halves. In particular
$$
 |U_{ij}|-r_jP(U_{ij})\longrightarrow0.
$$

No area was lost in the limit. Indeed $J_j(V)=|V|-r_jP(V)$ is nonnegative on each original approximant. The components discarded from either have total area at most $0.24$ because of the two large components. Their total $J_j$ is at most minus a fixed positive constant times their area by isoperimetry. Filling holes increases $J_j$ by at least the filled area. Both losses therefore tend to zero. Thus $U_{ij}$ converge in measure to the initial two sets. Every point in the open radius-$r$ enlargement of a limiting rectangle lies in the corresponding $U_{ij}$ eventually. This proves that the two initial sets contain the two rounded halves up to null sets. A separate argument is needed to rule out protrusions between them.

## 4. Why the gaps cannot be used

Write $E\supset S_1$ for the first cell, with $S_1$ on the left. Then $D=E\setminus S_1$ lies a.e. in the gaps between the two rounded halves and the square walls. We show that a non-null $D$ costs **strictly more** than $h|D|$ in additional perimeter.

In each gap use a unit field $V$ normal to a foliation by circular arcs of radius $0<s<r$, pointing away from their centers. In an outside corner use coordinates from that corner and the lower-left quarter arcs about $(s,s)$. At fixed height $y$ the abscissa $s-\sqrt{2sy-y^2}$ decreases from $y$ to $r-\sqrt{2ry-y^2}$ as $s$ increases from $y$ to $r$. The rest of the corner follows by swapping coordinates.

For a middle gap take coordinates from the midpoint of the side, $x$ to the right and $y$ into the square. For $0<y<r$ its slice is
$$
 -r+\sqrt{2ry-y^2}<x<r-\sqrt{2ry-y^2}.
$$
Use circles centered at $(r-2\sqrt{rs},s)$, tangent to the wall and externally tangent to the fixed right disk centered at $(r,r)$. The required arcs have
$$
 x=r-2\sqrt{rs}+\sqrt{2sy-y^2},\qquad
 \frac{ry}{2r-y}<s<r.
$$
The endpoints of this parameter interval give the right and left edges of the slice. The derivative $-\sqrt{r/s}+y/\sqrt{2sy-y^2}$ is strictly negative in the interval. These formulas prove coverage and smoothness inside. Reflect the coordinates for the other middle gap.

On all gaps $\operatorname{div}V=1/s>h$: the tangential derivative gives the circle curvature and the normal derivative has zero normal component since $|V|=1$. The field equals the outward normal of $S_1$ on its bordering arcs. The fields have continuous traces on smooth open edges, with finitely many endpoints excepted. On the right disk in the middle gap the trace is the inward normal of that disk.

For clarity, let $J$ be the length of $\partial^*D\cap\partial^*S_1$. By the perimeter formula for disjoint finite-perimeter sets,
$$
 P(E)-P(S_1)=P(D)-2J\ \ge\int_D\operatorname{div}V.
$$
Indeed the exterior flux on the common arcs is $-1$ per unit length and elsewhere is at most 1. This Gauss–Green bound can be applied separately in the gaps. One justification is to cut off disks of radius $\epsilon$ about the finitely many tips, at cost $O(\epsilon)$ in flux. Away from these tips the fields extend continuously to each gap closure and have bounded divergence on the gap. The formula follows by the BV trace formula on the smooth edge pieces, or by an interior cutoff in a boundary layer with the one-sided trace of $\mathbf1_D$. Outside the gap the trace of $\mathbf1_D$ is zero. Pass to the limit by positivity. Distinct gaps have no common edge. Thus $|D|>0$ implies $P(E)>h|E|$, a contradiction. Interchange left and right to finish Theorem A.

## 5. From sets to the two signs

Use the variational characterization of the second Dirichlet level by genus two, equivalently the two-partition formula at this level (see [Bobkov–Parini, §5](https://arxiv.org/abs/1706.07282)). In particular disjoint nonzero test functions give an upper bound by the larger Rayleigh quotient, by taking their normalized span. Each sign of an actual second eigenfunction is nonzero and has quotient $\lambda_2(p)$ by the weak equation.

Ramps of width $\epsilon$ inside $S_1,S_2$, equal to the distance from the complement divided by $\epsilon$ and capped at 1, give
$$
 \lambda_2(p)\le h\epsilon^{1-p}/(1-h\epsilon),\qquad 0<\epsilon<r. \tag{3}
$$
The strip area is at most $\epsilon P(S_i)$, by convexity and coarea. Thus $\limsup_{p\downarrow1}\lambda_2(p)\le h$. Each $v_p^\pm$ has integral one and total variation at most $p\lambda_2(p)^{1/p}$ by Hölder. Conversely, for any two such normalized nonnegative $BV$ functions on the square with disjoint supports a.e., at least one variation is at least $h$. Otherwise coarea supplies two positive-area disjoint levels with both ratios less than $h$. This proves the eigenvalue limit.

By BV compactness any sequence approaching 1 has a subsequence with both densities converging in $L^1$ and almost everywhere. The limits are disjoint and normalized, with variation at most $h$. For each limit a positive-area superlevel of ratio at most $h$ exists by coarea. Pairing with such a level of the other sign and applying Theorem A precludes any ratio below $h$ (on finite-perimeter positive levels). Thus almost all positive-area levels have ratio exactly $h$. Fixing a level of the opposite sign forces the same rounded half for almost every level. Normalization determines the heights. Lower semicontinuity and the variation upper bounds now give strict BV convergence. The possible limiting pairs form a finite orbit, so choosing the closest orientation for each $p$ yields the asserted convergence.

To see the strict sign claim, take a closed disk $\overline B_{2b}$ inside the open positive half, meaning $S_1$, with $b$ small. The variations of $v_p^+$ there tend to zero by strict convergence and lower semicontinuity on its complement. By slicing the annulus between $b$ and $2b$ there is a circle on which both the tangential variation and the $L^1$ error from the positive constant tend to zero. Indeed the integrals in radius are bounded by the disk variation and disk error. Continuity gives positivity on the whole circle. A nonzero negative part inside the circle, extended by zero, would have Rayleigh quotient $\lambda_2(p)$, yet the disk Cheeger inequality gives $p\lambda_2(p)^{1/p}\ge1/b$ (isoperimetry and coarea on its $p$th power). Take $1/b>h+1$. The strong minimum principle then gives strict positivity inside. A finite covering works for any compact subset. The other sign follows identically. In the stated open band every interior point off the midline lies in one open cell. On compact subsegments of the midline, horizontal segments of any sufficiently small fixed length centered there have opposite signs at their endpoints for all $p$ close enough to 1. This is the claimed local convergence of zeros. No sign conclusion inside a residual cusp is needed.

## 6. The boundary angle test for finite $p$

Suppose a bounded Dirichlet eigenfunction continuous up to the vertex of positive eigenvalue $\lambda$ in a straight sector $0<\phi<\Theta\le\pi$ near a boundary point has a single limiting separating ray $0<\alpha<\Theta$. Precisely, for each small $\epsilon>0$ and all sufficiently small radii the solution has one strict sign for $0<\phi<\alpha-\epsilon$ and the other for $\alpha+\epsilon<\phi<\Theta$. We claim $\alpha=\Theta/2$. This statement does not assume differentiability of the interface.

After reflection and a sign change suppose $\alpha<\Theta/2$ and the narrower side is negative. A sector of opening $\gamma<\pi$ has a positive $p$-harmonic function $H=\rho^k f(\phi)$, zero on its rays, with $k>1$ strictly decreasing in $\gamma$. See [Lundström and Singh, Lemma 3.1 and (1.5)](https://arxiv.org/abs/2111.02721). Equivalently
$$
 1-\gamma/\pi=(k-1)/\sqrt{k(k-(p-2)/(p-1))}.
$$
The right side increases strictly from 0 to 1.

Choose a small $d>0$. A sector $(-d,\alpha+2d)$ containing the narrow phase is strictly narrower than the inner sector $(\alpha+d,\Theta-d)$ of the positive phase. Write $k_N>k_W$ for their exponents. On the inner sector, comparison with a small multiple of its $p$-harmonic function on a truncated sector gives $u\ge c\rho^{k_W}f_W(\phi)$: on the outer arc the solution is strictly positive and $-\Delta_p u\ge0$ inside.

On the narrow side take $b=\theta k_N>k_W$ with $0<\theta<1$. The function $w=C H_N^\theta$ satisfies
$$
 \frac{-\Delta_p w}{w^{p-1}}
 =(p-1)(1-\theta)\theta^{p-1}|\nabla\log H_N|^p
 \ge (p-1)(1-\theta)\theta^{p-1}(k_N/\rho)^p.
$$
Truncate close enough to the vertex that this is at least $2\lambda$. On $0<\phi<\alpha+3d/2$ choose $C$ large enough to dominate $v=u^-$ on the outer arc. The angular boundaries have $v=0$ by the boundary condition and sign hypothesis. Here $v$ is a nonnegative subsolution of $-\Delta_p v\le\lambda v^{p-1}$ by truncation. For completeness test the two inequalities with
$$
 \frac{(v^p-(w+\varepsilon)^p)_+}{v^{p-1}},\qquad
 \frac{(v^p-(w+\varepsilon)^p)_+}{(w+\varepsilon)^{p-1}}
$$
respectively, taking zero off the positive set. The tests have zero trace and avoid the vertex by continuity. The difference of the left sides is nonnegative by the two Picone inequalities (or Young's inequality after differentiation). Its upper bound tends by dominated convergence to $-\lambda\int(v^p-w^p)_+$, so $v\le w$. The remaining angles are positive, giving $u^-\le C'\rho^b$ throughout.

Here is an explicit way to transfer the positive lower bound across the putative ray. Set $U(X)=u(\ell X)/\ell^{k_W}$ for small $\ell>0$. In the annular region $1/2<|X|<2$ inside the sector, $U\ge -q_\ell$ with $q_\ell=C''\ell^{b-k_W}\to0$. About the point of radius 1 and angle $\alpha+2d$ draw circles of radii $s_0=d/2$ and $s_1=4d$. For sufficiently small $d$ the larger disk is inside this region, and the smaller circle stays on a compact subangle of the inner positive sector. There $U\ge c_0>0$ uniformly. On the annulus between them the function
$$
 F(s)=c_1(s^{-m}-s_1^{-m})-q_\ell
$$
has $F\le U$ on the boundary if $c_1>0$ is fixed sufficiently small and $m>0$ satisfies $(m+1)(p-1)>1$. The radial formula in dimension two gives $-\Delta_p F$ strictly negative, bounded away from zero on this fixed annulus. Meanwhile $-\Delta_p U\ge-\lambda\ell^p q_\ell^{p-1}$. Weak comparison yields $U\ge F$. The point at unit radius and angle $\alpha-d/2$ is strictly inside the annulus, so eventually $U>0$ there, contradicting the sign hypothesis.

In the square continuity up to the boundary with value zero follows also by odd reflection in the sides (twice at a corner) and interior regularity. If the entire interior zero set is a chord, the two connected sides have opposite signs since a second mode changes sign. Thus a straight separating chord must therefore meet a side orthogonally or bisect a corner. A corner bisector is a diagonal. An axis-parallel chord must be central because the two rectangles would otherwise have different first eigenvalues by strict domain monotonicity, whereas the one-signed restrictions have the same eigenvalue and are first modes.

## 7. Finite ranges and tests for general interfaces

For $1<p\le201/200$ each sign occurs on **both** sides of each diagonal. More precisely, both $x+y$ and $1+x-y$ on each sign domain attain values below $0.999$ and above $1.001$.

Indeed the right isosceles triangle of legs 1 has Cheeger constant at least $H=2+\sqrt2+\sqrt{2\pi}>5.92$. To see the lower bound apply (2) at $s=$ area/perimeter to a smooth connected competitor after filling holes, which stays in the triangle by convexity. The core has area at least $\pi s^2$ and fits into a triangle of legs $1-(2+\sqrt2)s$. Thus $1/s\ge H$. Approximation and component selection give the bound generally. Failure of any crossing would confine a sign to a triangle with legs $1.001$, implying by coarea and Hölder
$$ p\lambda_2(p)^{1/p}\ge H/1.001. $$
But (3) with $\epsilon=1/1024$ and $h<5.7$ gives
$$
 p\lambda_2(p)^{1/p}\le
 p\big[ B\,1024^{p-1}\big]^{1/p}
 < 5.912 <5.92/1.001,\qquad B=5.7/(1-5.7/1024).
$$
The bound increases with $p$ since $B<1024$. The last comparison at $201/200$ uses integer powers.

For $p\ge15$ the range of each coordinate on **each** sign domain has width greater than $0.503$. The two disks of radius $R=1/(2+\sqrt2)$ at opposite corners, centered at $(R,R)$ and $(1-R,1-R)$, have disjoint interiors. The distance cones on the disks give
$$
 \lambda_2(p)\le R^{-p}(p+1)(p+2)/2.
$$
On an interval of width $w$, integrating a zero-trace function from the nearer endpoint and using Hölder gives $\int |f|^p\le (w/2)^p\int |f'|^p/p$ by integrating each half separately. Apply this on parallel slices of a sign part. Thus
$$
 w\ge 2R\left(\frac{2p}{(p+1)(p+2)}\right)^{1/p}>0.503.
$$
The parenthesized expression to power $1/p$ increases for $p\ge15$, since $p\,d\log[(p+1)(p+2)/(2p)]/dp<1$ while that logarithm exceeds 1. This excludes either midline as the entire zero set. Together with §6 this proves Theorem C.

The tests are necessary conditions. In particular interior convergence of a sequence of nodal sets in the band of Theorem B would not by itself imply straightness for any one member of the sequence.
