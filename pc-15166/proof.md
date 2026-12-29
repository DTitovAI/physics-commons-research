# Finite rigidity of the incircles of trivalent hyperbolic tilings

## 1. Result and scope

**Theorem.** In any edge-to-edge, vertex-transitive tiling of the hyperbolic plane by regular geodesic polygons with three faces at a vertex,

1. the packing by the inscribed disks is solid, for all admissible face orders,
2. the covering by the circumscribed disks is solid if the least face order is at least 13.

In the two assertions, arbitrarily repositioning any finite set of disks at the same radii, with all other disks fixed and preserving the indicated property, restores exactly the same collection of disks. Labels are immaterial. No continuous motion or prescribed bound on the moved patch is assumed.

This is a **partial result for [PC-15166](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15166)**. The covering problem for general smaller orders remains open here. In particular the proof of (1) applies to $(4,6,24)$ and the proof of (2) leaves that profile undecided.

The main addition to the earlier [two-order packing proof](https://github.com/DTitovAI/physics-commons-research/blob/bffc1f1a8040bea01fa8d0a91e0894203032a638/pc-15167/proof.md) is the three-order case. We pair angles of opposite signs on the same side, split high valences by cancelling auxiliary contributions, and choose three weights via a stationary condition with a quadratic correction. A divided difference handles orders arbitrarily close in reciprocal size. For coverings we use angular distortion and, when the least order is 13, a planar boundary count.

The proof is computer-assisted. Sections 2–6 reduce it to explicit inequalities. Sections 7–8 and the standard-library [certificate](check.py) verify them. [Verification details](certificate.md) specify the interval rules and the removable limiting case. [Sources and scope](sources.md) records earlier results.

### Notation

Use curvature $-1$. Adjacency gives a common side length $2t$ and transitivity a common sorted list of orders $(n_0,n_1,n_2)$, with repetitions. Put
$$
 U=\sinh t,\quad x_i=\pi/n_i,\quad
 w_i=\sqrt{U^2+\sin^2 x_i},\quad
 C_i=\cosh R_i=\frac{w_i}{\sin x_i},\quad
 \gamma_i=\cosh r_i=\frac{C_i}{\sqrt{1+U^2}},\quad
 a_i=\tanh r_i=\frac{U\cos x_i}{w_i}.
$$
Here $R_i,r_i$ are the circumradius and inradius. The half exterior angle of the original polygon is
$$
 d_i=\arctan(w_i/\cos x_i)=\arctan(U/a_i),\qquad
 \sum_i d_i=H=\pi/2. \tag{1}
$$
These formulas follow from the right triangle joining center, side midpoint and vertex. In particular $\cos d_i=\cos x_i/\cosh t$. Each $d_i$ increases with $U$ and decreases with order, so (1) determines $U$ uniquely, with $0<U<1/\sqrt3$ and $\sum 1/n_i<1/2$. For fixed $U$ the radii increase strictly with order.

The neighbors around a face whose order occurs just once at each vertex alternate between the two remaining labels when those labels differ. Around a face of repeated order in a two-order profile they alternate between that order and the singleton. Thus three distinct orders are even, and for two distinct orders the repeated order is even. The one-order case also follows from Section 3 by taking a single tangent slope.

## 2. The finite comparison

For each disk with center $P$ and radius $\rho$ give it the region minimizing
$$
 \cosh d(P,X)/\cosh\rho. \tag{2}
$$
In hyperboloid coordinates the comparisons are homogeneous linear inequalities. In Klein coordinates they are comparisons between affine functions after multiplication by the same positive factor. In the starting tiling the functions agree along each original side between neighbors. Indeed they agree at its endpoints, and the perpendicular at the common midpoint separates the centers in the required direction. This holds for either choice of radii, since $C_i/\gamma_i$ is common. For a point in a face compare with any other face by following a generic segment from its center to that point. At every crossing the new function is smaller at the endpoint than the old one. Limits cover exceptional segments. Hence the original cells are the original polygons.

After a finite change, outside a compact set all old minimizing sites remain and the finitely many repositioned sites cannot compete with the bounded original minimum. On a compact set comparison with a fixed site and the finite list of radii give a bound on distances to competing sites. Hence all relevant diagrams are locally finite, with bounded convex polygonal cells and only finitely many changes. For a covering the minimum is at most 1, so each cell lies in its disk. Keep only distinct full-dimensional cells, retaining a single copy for identical functions. Lower-dimensional ties and duplicate disks create no extra faces. Three distinct affine functions agreeing on an open side would make one a convex combination of the others, so they cannot all have strict regions. Thus no spurious vertices splitting a straight side are needed. Every true vertex has degree at least three.

For a packing, compare two sites on their joining segment. At the two facing disk endpoints the comparisons have opposite weak signs by disjoint interiors. The bisector therefore crosses between those endpoints at a perpendicular foot, whose distances to both sites are at least their radii. Equality for either distance requires tangency. This proves that every cell contains its disk, with the center strictly inside.

Write $\Delta$ for finite differences after cancelling the unchanged exterior. Euler's identity, applied inside a common large cutoff where the two diagrams agree near the boundary, gives
$$
 \Delta(V-E+F)=0,\qquad 2\Delta E\ge 3\Delta V,\qquad
 \Delta\sum k=2\Delta E\le 6\Delta F. \tag{3}
$$
Here $k$ counts sides of a cell. The inequality uses trivalence of the original diagram. Total area has difference zero. We have $\Delta F=0$ for a packing and $\Delta F=-m$ for a covering with $m$ missing positive-area cells. Each absent cell is charged to the order of its disk, including any duplicate.

**Propagation of equality.** Suppose every disk has its regular centered cell of the original order and all vertices have degree three. Starting from unchanged faces, at the endpoint of an already determined adjacent pair, the remaining corner angle fixes the order of the third face by (1). Its sector and side length determine the regular polygon. Continuing through the connected tiling restores all centers and radii.

## 3. Comparisons by number of sides

Write area divided by two as $\sum y-\pi$ in a convex polygon, where $y$ ranges over half exterior angles. We use two sharp bounds on $k$-gons belonging to a site of order $n$.
$$
 P_n(k)=k\arcsin(\gamma\sin(\pi/k))-\pi\ \le\ \text{half area}\quad\text{in a packing},
$$
$$
 Q_n(k)=k\arctan(C\tan(\pi/k))-\pi\ \ge\ \text{half area}\quad\text{in a covering}. \tag{4}
$$
Both are equalities only for the corresponding regular polygon centered at the site.

For the first, shift each supporting line inwards to tangency with the contained disk. The new compact polygon has the same number of sides since each distinct line has its own contact point. The gaps in consecutive contact normals are $2z_j<\pi$ with sum $2\pi$. A gap of at least $\pi$ would leave a ray in all the inner half-planes. The right triangles give half exterior angles $\arcsin(\gamma\sin z_j)$ in the tangential polygon. Jensen's inequality for this strictly convex function proves (4) and shows that the mean is in the feasible domain. An infeasible smaller side count gives no constraint.

For the second, use the Klein chart centered at the site. A point at distance $s$ has Euclidean radius $\tanh s$. In orthonormal radial and transverse directions the scale factors are $\operatorname{sech}^2 s$ and $\operatorname{sech}s$. A linear map with ratio $K\ge1$ of major to minor scale takes two oriented directions separated by $2y<\pi$ to an angle at least $2\arctan(\tan y/K)$. Indeed, measuring from the major axis the transformed angle has derivative $K/(K^2\cos^2 z+\sin^2 z)$. Its integral over an arc of length $2y$ is minimal when centered on that axis, by evenness, periodicity and monotonicity on $[0,\pi/2]$. Apply this to the incoming and outgoing tangent vectors. Straightness of the images and $s\le R$ give
$$
 g_C(y)=\arctan(\tan y/C), \qquad \sum g_C(y)\le\pi. \tag{5}
$$
This also works with the site outside the polygon. The function is strictly convex for $0<y<\pi/2$, giving (4). Equality requires equal $y$, every vertex at radius $R$, and the exterior turn bisected by the transverse direction. In the Euclidean image, reflection in the radial line thus exchanges the two incident chords. All chords are equal, proving regularity.

Set $F_n=-P_n$ or $F_n=Q_n$ as appropriate. These are strictly increasing, strictly concave functions of real $k$ on their domains. Indeed for $k h(\pi/k)$ the second derivative is $(\pi/k)^2 h''(\pi/k)/k$, with strictly negative sign for $h=-\arcsin(\gamma\sin x)$ or $h=\arctan(C\tan x)$. A common positive number $D$ satisfying
$$
 F_n(n+1)-F_n(n)<D<F_n(n)-F_n(n-1) \tag{6}
$$
for every order suffices. The right inequality is omitted for infeasible $n-1$. Then $F_n(k)-F_n(n)\le D(k-n)$ with equality only at $n$. In the packing case sum this for negative half areas and use (3). In the covering case a missing order-$n$ cell contributes, after (3), at most $D(n-6)-Q_n(n)<0$. Indeed $Q_n(2)=0$ by continuous extension and concavity gives $Q_n(n)>(n-2)D$ for the orders used below. So equality in the total comparison forces no loss, regularity, unchanged counts and trivalence. Section 2 applies. For a single order one can take $D=F_n'(n)$ directly.

The certificate verifies that on $(4,6,24)$ the forward difference at 4 exceeds the backward difference at 24 in both problems. We now give a different test for the packing.


## 4. A signed angular comparison for packings

### 4.1 Contributions at a vertex

At a diagram vertex $Z$ denote the common minimum in (2) by $\sqrt{1+v^2}$. Here $v>0$ since different contact points on the boundary of a disk cannot be the same point of three packed disks. For an incident edge let $B$ be the perpendicular foot from the centers on its supporting line. For site $P$ put $s=d(P,B)$ and $h=d(Z,B)$. Use magnitudes
$$
 \delta=\pi/2-\angle PZB,\qquad \xi=\angle BPZ.
$$
The common sign for both sites of this edge is positive if its ray from $Z$ points toward $B$, negative if it points away. If $Z=B$ assign both magnitudes zero. By the right triangle formulas,
$$
 \tan\delta=\sinh h/\tanh s,\qquad
 \tan\xi=\tanh h/\sinh s=\tan\delta/\cosh d(P,Z),\qquad
 \cosh s\cosh h=\gamma_i\sqrt{1+v^2}. \tag{7}
$$
The signed $\xi$ sum to $2\pi$ at each center, by adding the visual angles of its sides. The directed gap between consecutive center rays at $Z$ is $\pi$ minus the two signed $\delta$ on that edge. Indeed both centers are strictly inside their respective sectors, and the angles from the center rays to the intervening edge ray are $\pi/2$ minus the corresponding signed $\delta$. Thus the sum of signed $\delta$ at degree $j$ is $(j-2)\pi$.

For positive weights $W_i$ depending only on the order, attach to each end of a side on its type-$i$ cell the signed number
$$
 \sigma (W_i\gamma_i\xi-\delta),\qquad \sigma\in\{-1,0,1\}. \tag{8}
$$
Its total sum has zero change, since the centers of each type retain their total angular count and $\Delta(2E-2V)=0$.

### 4.2 Reduction to triples

Triangulate the cyclic list of center rays at each vertex by a fan in an abstract convex polygon. Consecutive rays of a resulting triple use their directed cyclic gap. For a new diagonal the two centers have equal value (2) at $Z$, and their bisector has a foot between them with $s$ at least the corresponding radius. Use (7) with a positive sign for a gap below $\pi$, a negative sign for a gap above $\pi$, and zero at $\pi$. Indeed the smaller gap is the angle in the triangle of the two centers with $Z$, and the segment to the foot divides that angle into the two angles of (7). At gap $\pi$ the foot is $Z$.

A diagonal occurs twice with complementary gaps to $2\pi$, so its contributions cancel exactly. Within each triple the signed $\delta$ sum to $\pi$. At most one edge can have a nonpositive sign, since the three directed gaps are positive and sum to $2\pi$. This construction uses no geometric triangulation by the actual center segments.

For one type define
$$
 D_i(v)=\arctan(v/a_i),\qquad
 X_i(v)=\gamma_i\arcsin(\sin D_i(v)/\gamma_i),\qquad
 G_i(v)=W_i X_i(v)/D_i(v),\quad f(v)=(1+v^2)^{-1/2}.
$$
Then $\delta\le D_i(v)$ by (7), with equality at tangency. At the upper endpoint $\gamma_i\xi=X_i(v)$. For $L=\cosh d(P,Z)>1$ the function $\arctan(\tan\delta/L)$ is strictly convex for $0<\delta<\pi/2$. Its chord from zero proves, for a positive contribution,
$$
 W_i\gamma_i\xi-\delta\le(G_i(v)-1)\delta. \tag{9}
$$
Also $X_i'=fD_i'$ by differentiation, so $G_i$ decreases strictly. At the original vertex $D_i(U)=d_i$ and $X_i(U)=\gamma_i x_i$.

For any triple $I$ of indices, allowing repeats, define
$$
 \sum_{i\in I} D_i(v_I)=H,\qquad
 v_I=\sqrt{\frac{a_i a_j a_k}{a_i+a_j+a_k}}\quad(I=(i,j,k)).
$$
The expression follows by tangent addition, with all three angles acute. The signed sum and the six upper bounds give $v\ge v_I$. Equality requires six positive saturated bounds. For the target multiset $I_0=(0,1,2)$, $v_{I_0}=U$.

### 4.3 Pairing the negative ends

For each real side with a negative end, assign both ends of (8) to its positive end. We call the side paired there. Denote their parameters by $v_-<v_+$, with $h_-<h_+$, and likewise $\delta_-<\delta_+$. For a virtual diagonal use the same assignment with both parameters equal and both differences zero. A zero end needs no transfer. Differentiating (7) at fixed $s$ gives
$$
 \frac{d(\gamma_i\xi)}{d\delta}=\frac{\gamma_i}{\cosh s\cosh h}=f(v).
$$
Consequently a paired half contributes at most
$$
 (W_i f(v_-)-1)(\delta_+-\delta_-). \tag{10}
$$

If the edge types are $i,j$, the two negative magnitudes have sum $L>0$. The four remaining halves of the donating triple have capacity at most $D_i(v_-)+D_j(v_-)+2D_0(v_-)$. Hence
$$
 L\le K_{ij}(v_-)\le K_{ij}(v_+),\qquad
 K_{ij}(v)=2D_0(v)+D_i(v)+D_j(v)-\pi.
$$
It follows that $v_->m_{ij}$ where
$$
 m_{ij}^2=\frac{a_0^2(a_i+a_j)+2a_0 a_i a_j}{2a_0+a_i+a_j}.
$$
This is the unique positive zero of $K_{ij}$ by sine addition. We bound the factor before subtracting 1 in (10) by $W_i f(m_{ij})$.

### 4.4 A finite list of sufficient tests

At a receiving triple let $M_*$ be the subset of its three edge positions receiving a transfer. For each of its six slots $s$ write $i(s)$ for the type. Use the following coefficients $g_s$ and retained amounts $b_s$.

* For an ordinary positive half use $G_i(v),\delta$. For a zero or donating half use $G_i(v),0$.
* For a receiving half on $ij$ use $W_i f(m_{ij}),\delta_+-\delta_-$.

The resulting sum at this triple is at most $\sum_s(g_s-1)b_s$. We have $0\le b_s\le D_{i(s)}(v)$ and
$$
 \sum_s b_s\ge \pi-\sum_{ij\in M_*} K_{ij}(v).
$$
Dropping an outgoing negative half increases the signed angular sum. Each incoming edge reduces it by at most the stated amount. Therefore the following expression is an upper bound for every real $\mu\le1$.
$$
 (\mu-1)\left(\pi-\sum_{ij\in M_*}K_{ij}(v)\right)
       +\sum_s (g_s-\mu)_+ D_{i(s)}(v). \tag{11}
$$
If all coefficients are strictly below 1, we already have nonpositivity and strictness when any retained amount is positive.

The tests verified in Section 7 for the orders requiring this part of the proof are as follows.

* All paired coefficients are below 1. All ordinary coefficients are below 1 from $v=3/4$ onwards.
* At $v_I$, $T_I(v_I)=\sum_{i\in I}W_i X_i(v_I)$ is strictly below $H$ except at the target multiset of orders, where it equals $H$.
* For $v_I<v\le3/4$ and no receiving edge, either all coefficients are strictly below 1 or (11) is strictly negative for some $\mu\le1$.
* With transfers, test every subset of size 1 or 2 for $v_I\le v\le3/4$ where every selected $K_{ij}(v)>0$. The same alternatives suffice. With three transfers every coefficient is already below 1.

At $v=v_I$ with no transfers the bound from (9) is $2T_I(v_I)-\pi$. A transfer at that value is tested separately. In particular each old vertex has zero sum. Only finitely many transfers and changes occur. Since the total change is zero, no resulting triple can be strictly negative.

If the original degree at a new diagram vertex exceeds three, a fan ear has two real edges, hence at least one positive real edge with strictly positive retained amount. Its virtual diagonal is either zero, donating or receiving. It cannot be an ordinary positive edge without a transfer. Thus this ear cannot have equality, including the saturated case with no transfers. This excludes all degrees above three. For a real triple at least two real sides are positive. Equality forces the target orders, $v=U$ and full positive saturation. The supporting feet are between the side ends and $\xi=x_i$ on each half. At the center every side thus subtends $2x_i$ with supporting distance $r_i$. The cells are regular and have their original orders. Propagation completes the packing comparison.


## 5. Large orders in both problems

The common slope (6) works for all packing profiles of minimum order at least 12 and covering profiles of minimum order at least 14. Write $N$ for the largest order, and set
$$
 D_P^0=U-\arctan U,\qquad D_Q^0=\arctan U-\frac{U}{1+U^2}.
$$
In the packing case take $D=D_P^0$ for $N\ge50$ and $D_P^0+0.0008$ otherwise. In the covering case take $D=D_Q^0$ for $N\ge80$ and $D_Q^0+0.0004$ otherwise.

For $x=\pi/n$, $w=\sqrt{U^2+\sin^2 x}$, $d=\arctan(w/\cos x)$, the tangent slopes $F_n'(n)$ are
$$
 A_P=xw/\sin x-d,\qquad A_Q=d-\frac{xw}{(1+U^2)\sin x}.
$$
At fixed $U$ their derivatives in $x$ are respectively
$$
 \frac{U^2}{w}b(x),\qquad
 \frac{U^2}{(1+U^2)w}(\sin x-b(x)),\qquad
 b(x)=\frac{\sin x-x\cos x}{\sin^2 x}.
$$
Both are positive here, since the numerator of $b$ is $\int_0^x t\sin t\,dt$ and $\sin x\ge0.98x$ for $x\le\pi/12$. Thus $A_P>D_P^0$ and $A_Q>D_Q^0$ by taking the limit at zero.

For the **backward** differences, when a positive increment to $D^0$ is used, the second derivative on $n-1\le z\le n$ gives the required margin. For packing, the absolute second derivative of $h$ in Section 3 is
$$
 \frac{\gamma(\gamma^2-1)\sin y}{(1-\gamma^2\sin^2 y)^{3/2}},
 \qquad y=\pi/z.
$$
It increases up to the domain endpoint, so $-F_n''(z)\ge U^3(x\cot x)^2/n$ by evaluation at $z=n$ and $w\ge U$. For covering that absolute second derivative is
$$
 \frac{2C(C^2-1)\sin y\cos y}{(1+(C^2-1)\sin^2 y)^2}.
$$
Using $\sin y\ge\sin x$, $\sin y/\sin x\le n/(n-1)$ and $y\le\pi/13$ gives
$$
 -F_n''(z)\ge \frac{2U^3\cos(\pi/13)}{n(1+U^2(14/13)^2)^2}.
$$
The backward difference exceeds the tangent slope by at least half these lower bounds. For packing use $U>0.476$, $x\cot x\ge\cos(\pi/12)>0.96$, $n<50$. For covering use $0.517<U<0.578$ and $n<80$. The corrections exceed $0.0008$ and $0.0004$ respectively.

For the **forward** differences with $n\ge32$, $x<0.1$ gives $0.99x\le\sin x\le x$ and $0.33x\le b(x)\le x/(3\cdot0.99^2)$. Integration yields
$$
 A_P-D_P^0<1.7 U/n^2,\qquad
 A_Q-D_Q^0<3.4 U/((1+U^2)n^2).
$$
Take $n\le z\le n+1$, $l=n/z\ge32/33$. Then $\sin(lx)\ge l\sin x$. For packing, $1-\gamma^2\sin^2(lx)\le (1+(1-l^2)U^2)/(1+U^2)<1.022/(1+U^2)$. For covering $1+(C^2-1)\sin^2(lx)\le1+U^2$. Substituting into the same derivative formulas yields
$$
 -F_n''(z)\ge
 \begin{cases}
 U^3 l^4(x\cot x)^2/(1.022^{3/2}n)>0.8 U^3/n,\\
 2U^3 l^4\cos x/((1+U^2)^2 n)>1.7 U^3/((1+U^2)^2 n).
 \end{cases}
$$
Half of each last bound exceeds the corresponding excess even at the lower $U$ bounds above. This proves the strict forward comparison. For smaller $n$ the finite checks in [certificate.md](certificate.md) bound the excess on the entire allowed $U$ intervals. The same certificate checks the lower bounds on $U$ by (1) using $(12,12,12)$, $(12,12,50)$, $(14,14,14)$ and $(14,14,80)$.

## 6. Coverings of least order 13

Parity forces $(13,n,n)$ with even $n\ge14$. The integer slopes (6) for $14\le n<300$ are checked directly. For the rest a further geometric argument is needed.

Write $A=C_{13}$ and $B=C_n$ with subscripts here denoting orders. Put
$$
 d=\arctan(A\tan(\pi/13)),\quad b=\arctan(B\tan(\pi/n)),\quad
 e=\arctan(A\tan(\pi/14)),\qquad d+2b=H.
$$
Use the tangent slope $D=Q_n'(n)>0$. In the final diagram mark exactly the cells of order-13 disks having $k\ge14$ sides. Let $m_*$ be their number. For each corner of half exterior angle $y$ assign a reference $\eta$ and a nonnegative loss
$$
 J_C(y;\eta)=\eta-y+\frac{g_C(y)-g_C(\eta)}{g_C'(\eta)}.
$$
Here $g_C$ is from (5). Take $\eta=b$ at the large disks, $\eta=d$ at unmarked small disks, and $\eta=e$ at the marked ones. For an order-$s$ disk and a reference corresponding to $k_0$ sides, (5) gives
$$
 \text{half area} \le Q_s(k_0)+Q_s'(k_0)(k-k_0)-\sum J_C(y;\eta). \tag{12}
$$
Indeed the slope is $\eta-g_C(\eta)/g_C'(\eta)$.

For $n\ge300$ the interval bounds in `thirteen` in [check.py](check.py) give
$$
 0<D,\quad Q_{13}'(14)<D,\quad 14e-13d-D<0.00014,
 \qquad A^{-2}<0.17,\quad 0.50<b<e<d<0.56,
$$
$$
 e+2b,\ 2e+b <H-0.0155,\qquad
 e+d+b,\ 2e+d>H+0.0155. \tag{13}
$$
Also $Q_{13}'(13)>D$ by the monotonicity in Section 5. Consequently the right-hand side of (12) is at most the old half area plus $D(k-s)$, plus $0.00014$ for a marked face only, minus the losses. Missing cells give strictly negative contributions as in Section 3 because $D\le Q_s'(s)$.

**Boundary cost.** For $|y-\eta|\le0.04$ we have
$$
 J_C(y;\eta)\ge\tfrac14(y-\eta)^2.
$$
In fact, with $z=C^{-2}\le0.17$, its second derivative is
$$
 \frac{2(\cos^2\eta+z\sin^2\eta)(1-z)\sin y\cos y}
 {(\cos^2 y+z\sin^2 y)^2}>\tfrac12 .
$$
On $[0.45,0.61]$ use $\sin y>0.43,\ \cos y>0.81,\ \cos^2\eta>0.71$ and denominator at most $(1-0.83\cdot0.43^2)^2$. Beyond the neighborhood convexity keeps the loss at least $0.0004$. The tangent slope bounds at the two endpoints also give the global bound $J_C\ge0.02|y-\eta|-0.0004$.

Count one half unit at each end of each edge separating a marked and an unmarked face. A mixed trivalent vertex gets one unit. With one or two marked faces, (13) shows that the sum of the references differs from $H$ by more than $0.0155$ (replacing $b$ by $d$ only increases a sum). The actual $y$ sum to $H$. If all deviations are within $0.04$, Cauchy's inequality gives total loss greater than $0.0155^2/12>0.000020$. A larger deviation costs even more. At degree $j\ge4$, $\sum |y-\eta|\ge(j-2)H-0.56j>0.22j$. The global linear bound gives loss greater than $0.000020j$, sufficient even for $j$ units.

The marked cells form a finite simple planar adjacency graph. Draw edges across shared sides from interior points, and use convexity to exclude two distinct shared sides of a pair. Thus at most $3m_*$ edges are internal. The marked cells have at least $14m_*$ sides counted with multiplicity, so at least $8m_*$ sides lead out. Summing (12), the total allowance $0.00014m_*$ is smaller than the boundary cost $0.000020\cdot8m_*$ if any cell is marked. This contradicts conservation of area and (3). With no marked cells the inequalities force no missing disks, trivalence, $k=s$ at all small disks and zero losses. Equality in (5) then also forces $k=n$ at the large disks. All polygons are regular by Section 3. Propagation proves the covering assertion.


## 7. The three weights and the tests over continuous parameters

For $4\le n_0\le11$ write $p_i=D_i'(U)=a_i/(a_i^2+U^2)$, $g=H/3$ and
$$
 E=\tfrac{3}{1000} U(d_0-d_1)^2,\qquad (e_0,e_1,e_2)=(2E,-E,-E).
$$
Solve for the three weights and one common real $M$ by
$$
 W_i X_i(U)=g+M(d_i-g)+e_i,\qquad
 M\sum p_i=f(U)\sum W_i p_i. \tag{14}
$$
The last equation makes the derivative of $\sum(W_i X_i-M D_i)$ vanish at $U$. The small bias moves the all-middle triple below its allowed maximum while preserving the sum and the equality at the target. If $n_0=n_1$ the bias is zero, and if $n_1=n_2$ the two biases agree. Thus equal orders have equal weights. The certificate checks a nonzero denominator and positive weights. Summing the first three equations gives $T_{I_0}(U)=H$ exactly.

For clarity, here is the full parameter partition used by the code. In the three-order case enumerate increasing even orders from the following starting sets, retaining the strict order condition.

* $4,6,r$ with $r\ge14$, $4,8,r$ with $r\ge10$, or $4,q,r$ with $q\ge10$,
* $p,q,r$ with $p\in\{6,8,10\}$ and $q\ge p+2$.

If there are two types with a singleton first, take $p=4,\ldots,11$, with $q=r$ the even integers greater than $p$ starting at 10 for $p=4$, and at least 8 otherwise. If the repeated order comes first, it is 6, 8 or 10 and the last order is any larger integer. These are precisely the possibilities in this range by the angle sum and parity. For fixed $p$ use intervals in $\sin^2(\pi/q)$ and $\sin^2(\pi/r)$, including zero as a limit. Each successful test covers the whole relevant part of its box. Splits are in the integer orders, with an unbounded last interval. We impose the strict tangent comparison only on triples with multisets of orders different from the original. No uniform positive gap is assumed as orders merge.

All triples use the test in Section 4.4. Positions, including equal types, are kept separately when enumerating receiving subsets. Here are the tests between the first possible parameter $v_I$ and the cutoff, written to explain how the equality case is handled without testing a strict inequality at its boundary.

* On $[l,h]$, use upper bounds on $G_i(l)$ and $D_i(h)$, and for a receiving edge upper bounds on $W_i f(m_{ij})$ and $K_{ij}(h)$. A nonpositive last bound or $h<m_{ij}$ excludes that choice. Test (11) with $\mu$ equal to any one of the upper coefficient bounds capped at 1. Each such choice is a constant, so success at any one suffices.
* Without a transfer one additional test takes $\mu\le1$ below all $G_i(h)$, permitting equality. Then (11) equals
$$
 2(T_I(v_I)-H)+
 2\int_{v_I}^v \sum_{i\in I}(W_i f(z)-\mu)D_i'(z)\,dz .
$$
It suffices that the integrand have a strictly negative upper bound on $[v_I,h]$, using $f(v_I)$ for $f(z)$. This proves strictness at every $v>v_I$. At $v_I$ the tangent test applies.
* If needed, subdivide the distance interval and then the order ranges. The code terminates successfully only if every required branch passes. The case of two equal large parameters approaching one another is treated by the analytic division in [certificate.md](certificate.md), using strict inequality of the actual orders when the two types are different.

The resulting counts in [checks.txt](checks.txt) are counts of verified boxes. They include infinite tails. This establishes the tests of Section 4.4.

## 8. The remaining triangular faces

If $n_0=3$, the profile must be $(3,2p,2p)$ with $p\ge7$. We include the reduction for completeness. Begin with a regular hyperbolic $\{p,3\}$ tiling, with face center $O$, side midpoint $M'$ and vertex $V$. The angle of $OM'V$ at $O$ is $\pi/p$, at $V$ it is $\pi/3$. In this right triangle intersect the angle bisector at $O$ with $M'V$ at $Z$, and drop $ZT$ perpendicular to $OV$. Reflection gives $OT=OM'$ and $ZT=ZM'$. Cut along $ZT$ in each such flag. The reflected pieces fit into regular $2p$-gons about $O$ and equilateral triangles about $V$, with side length $2ZT$. Indeed consecutive normals at $O$ are separated by $\pi/p$, and those at $V$ by $2\pi/3$, with the same half-side lengths in the intervening sectors. The resulting tiling has the desired profile. Formula (1) fixes its side length and the two incident orders along each edge force the third at its other endpoint. Aligning one vertex with its three faces therefore identifies it with any given tiling of this profile.

The $2p$-gon incircles alone are the incircles of $\{p,3\}$. Applied just to them the one-order proof in Section 3 restores them all. The other disks have radius $VT$, so their centers must be at distance at least $OM'+VT=OV$ from every such face center. Within a closed regular $p$-gon equality with this maximum occurs only at its vertices by strict convexity of a hyperbolic disk. All those vertices were occupied, and a finite repositioning without overlap thus restores all occupants. This finishes both assertions of the theorem.

