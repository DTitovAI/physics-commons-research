# An E6 density obstruction for independently deformed four-dimensional layers

This is a restricted upper bound for [Problem 54](https://openrsi.foundation/openrsi-physics/#task-frontier-e6-packing). The benchmark asks for a global proof or a denser example. Neither is claimed. For comparison, [Salmon, arXiv:2607.25254v1](https://arxiv.org/html/2607.25254v1) discusses the cylinder problem for translates of a common lattice and the linear programming question. Here the lattice, metric, orientation and translation may vary independently from one parallel four-flat to the next. The argument below uses a planar area allocation. The four-dimensional lemma is shared with our companion five-dimensional analysis.

## Theorem

Normalize the minimum distance to $\sqrt2$, with ball radius $1/\sqrt2$. Take a packing in $\mathbb R^4\times\mathbb R^2$ consisting of full fibers $(b_i+B_iD_4)\times\{p_i\}$, one at each distinct planar center. Use invertible $B_i$. Write $M_i=B_i^TB_i$ and $u_i=\operatorname{tr} M_i-4$. The following cases may be mixed freely across fibers.

* $u_i\le13/20$, with general metric,
* $u_i\le9/10$, with diagonal metric, or
* $M_i=s_i I$ with $1\le s_i\le5/3$.

Then the upper density is at most $\pi^3/(48\sqrt3)$, with no periodicity assumption. For a periodic planar pattern with periodic fiber metrics, equality requires undistorted fibers on a unit triangular array, with a common lattice orientation. A scalar fiber has a length multiplier $\sqrt s$ and can have any orientation.

## Variable separation in the plane

Suppose a finite collection of points $p_i$ has positive parameters $r_i$ with distances at least $\max(r_i,r_j)$. Around each point draw a disk of radius $r_i/\sqrt3$ and keep the part where
$|x-p_i|^2-r_i^2/3$ is smallest among the sites. These pieces have disjoint interiors. Each piece has area at least $\sqrt3\,r_i^2/2$.

Indeed no point lies in three open disks. The vectors to any two centers from such a point would make an angle greater than $120^\circ$ by the cosine law and the separation condition. Three such directions cannot coexist. A point at a center is in no other disk. The dividing line from a neighbor at distance $d$ is at distance
$$\frac{d^2+(r_i^2-r_j^2)/3}{2d}\ge r_i/2$$
from $p_i$, by $d\ge\max(r_i,r_j)$ (split into $r_j\le r_i$ and $r_j\ge r_i$). Thus each removed circular segment subtends at most $\pi/3$. Removed open segments are disjoint, since the winning neighbor has negative power wherever it cuts the open disk. The arcs also have disjoint interiors. In a sector of angle $\theta\le\pi/3$ the retained triangle has area fraction $\sin\theta/\theta\ge3\sqrt3/(2\pi)$. Uncut sectors retain everything. This proves the bound. Equality requires six full cuts, each from an equally sized neighbor at distance $r_i$. The same local proof works for a locally finite collection with uniformly bounded radii.

## Four-dimensional cost lemma shared by Problems 53 and 54

Use $D_4=\{z\in\mathbb Z^4:\sum z_i\text{ even}\}$. A fiber $b+BD_4$ with $B$ invertible has volume per point $V=2\sqrt{\det M}$ for $M=B^TB$. Write $R$ for its covering radius. Under the minimum distance constraint $\sqrt{2}$, the following table suffices for $R^2<2$ and
$$\det M\,(2-R^2)^k\ge1,\qquad\text{equivalently}\qquad V(\sqrt{2-R^2})^k\ge 2.\tag{1}$$
In each row use *either* bound on $u=\operatorname{tr}M-4$. Equality in (1) requires $M=I$ within these trace classes.

| $k$ | general $u\le U$ | diagonal $u\le U_d$ |
|---|---|---|
| 1 | $37/50$ | $5/2$ |
| 2 | $13/20$ | $9/10$ |

**Cross cells.** Each integer unit cube has eight even corners. Their convex hull is the region left by cutting off the odd corners at $\ell^1$ distance one. The removed corner simplices have disjoint interiors. Every cutting face is the convex hull of the four adjacent even vertices. Any vertex of the remaining polytope either lies on such a face or is an even cube corner. This hull is a regular cross polytope about the half-integer center since its eight radii are four orthogonal unit vectors and their negatives. The regions cut off around each odd integer together form the coordinate cross polytope. In either type the vertices are in $D_4$, and the sums and differences of distinct orthogonal radius vectors are lattice contacts of squared length two.

In either orthonormal cell frame write $M=I+T$, $d_i=T_{ii}$. Trace and determinant are unchanged. Testing the contacts gives
$$ d_i+d_j\ge2|T_{ij}|\quad(i\ne j),\qquad u=\sum_i d_i\ge0.$$
At $u=0$ these imply $T=0$. For a point of the untransformed cell write $y$ for its coordinates relative to the center, $a_i=|y_i|$, so $\sum a_i\le1$. Put weight $a_i$ on the corresponding signed vertex and split the remaining weight equally between the two vertices on an axis of minimum $d_i=m$. This represents $y$ as a mean. Its minimum squared distance to a vertex after applying $B$ is bounded by the mean squared distance
$$ F(M,y)=1+m+\sum_i(d_i-m)a_i-y^TMy.\tag{2}$$

**Joint estimate.** Fix $y$ and the minimum axis. On this set $F$ is affine in $M$. Hence the expression $\log\det M+k\log(2-F(M,y))$ is concave where defined. We keep the two factors together. It is enough to check the identity and the following corners at $u=U$. At the identity $F\le1$.

To see the reduction, first scale $T$ radially to trace $U$ when $u>0$. Every other diagonal is at least $|m|$. At fixed $m$ distribute the excess $U-m-3|m|$ to a single other coordinate and take convex combinations. Interpolating $m$ on $[-U/2,0]$ and $[0,U/4]$ gives mixtures of permutations of
$$ U(1,0,0,0),\qquad U(-1,1,1,1)/2,\qquad U(1,1,1,1)/4 $$
with the same minimum axis. The off-diagonal ranges split with the same weights because each half-width $(d_i+d_j)/2$ is linear. Within each box take all independent endpoint signs. These corners are positive definite as also follows below.

* **One high axis.** The nonzero eigenvalues of $T/U$ are $3/2,-1/2$ by restricting to that axis and the signed sum of the other axes. Thus $\det M=D=(1+3U/2)(1-U/2)$. For $z$ the absolute coordinate on the high axis, each other axis contributes at most $Uza_j-a_j^2\le U^2z^2/4$ to (2). Hence $F\le1+Uz-Dz^2\le1+U^2/(4D)$.
* **Three high axes.** By sign changes the active triangle has all positive or all negative off-diagonals. The spectra of $T/U$ are $(3/2,-1/2,0,0)$ and $(1,1,-1/2,-1/2)$. The smaller determinant is $E=(1+U)^2(1-U/2)^2$, since $E-D=-U^3(2-U)/4$. Let $a$ be the sum of the three absolute coordinates on the high axes. Using the minimum eigenvalue gives $F\le1-U/2+Ua-(1-U/2)a^2/3$. As $U\ge1/2$ the maximum on $[0,1]$ is at one, giving $F\le(2+2U)/3$.
* **Uniform diagonal.** Diagonal dominance gives positive definiteness. Here $F\le1+U/4$. The determinant is minimized at all negative off-diagonals. In its permutation expansion the transposition terms are fixed, the three-cycle terms are minimized when their sign products are negative, and the four-cycle terms when positive. All negative entries off the diagonal achieve these minima simultaneously. The determinant is then $N=(1-U/2)(1+U/2)^3$.

At both prescribed endpoints $F\le1+U/4$. In the order just listed the lower bounds on $\det M(2-F)^k$ are
$$ D(1-U^2/(4D))^k,\quad E((4-2U)/3)^k,\quad N(1-U/4)^k.$$
For $k=1$ they are $2981/2500$, $630868581/625000000$, $26405223957/20000000000$. For $k=2$ they are $241081/213300$, $64304361/64000000$, $18044339031/16384000000$. All exceed one. Interpolation gives $R^2\le1+u/4$ and (1) in the general ranges. For each fixed positive $u$ the log estimate has a uniform positive margin, since the endpoint weight is $u/U$.

**Diagonal ranges.** In the original coordinates suppose $M$ is diagonal with entries $b_i>0$. Then $R^2=\sum b_i/4$. Round to integers with absolute errors $x_i\le1/2$. For even parity the desired bound is clear. Otherwise change the rounding on the coordinate minimizing $t=b_i(1-2x_i)$. Since $x_j\le(1-t/b_j)/2$, the squared cost after correction is at most $\sum b_j/4-t+t^2\sum b_j^{-1}/4\le\sum b_j/4$. The all-half point attains equality.

Here $b_i\ge1/2$ by testing $2e_i$. For fixed $u$ the minimum product of the $b_i$ occurs among permutations of
$$
(1,1,1,1+u),\quad
(1-u/2,1+u/2,1+u/2,1+u/2)\ (u\le1),\quad
(1/2,3/2,3/2,1/2+u)\ (u\ge1).
$$
Indeed apply the minimum-diagonal argument with $m\ge-1/2$ and concavity of log product. The uniform vector is an average of permutations of the first vector. Multiply each product by $(1-u/4)^k$ and use log concavity on its interval intersected with $[0,U_d]$. For $k=1$ the endpoint pairs are $(1,21/16)$, $(1,81/64)$ and $(81/64,81/64)$. For $k=2$ they are $(1,(19/10)(31/40)^2)$ and $(1,257816119/256000000)$. This proves the diagonal assertions.

## When a short gap forces identical lattices

Write $H=D_4^*=\mathbb Z^4\cup(\mathbb Z+1/2)^4$. Its squared norms are integers, its minimum distance is one, and the four classes in $H/D_4$ will be called colors. Each vector in $H$ of squared norm two is in $D_4$. For integer vectors this is parity, and for half-integers four odd squares sum to four modulo eight.

Use the unit cross polytopes of the four-dimensional lemma. If a point has squared distance at least $1-e$ to $D_4$ with $0\le e<3/16$, its displacement $y$ from its cell center satisfies, with $t=|y|$ and $m=\max|y_k|$ in the cell frame,
$$2m-t^2\le e,\qquad t^2\le m,\qquad t\le 2m.$$
The first inequality tests the nearest vertex. The second uses the unit $\ell^1$ bound. Consequently $m\le e$, $t\le2e<1/2$ and $t-t^2\le e$. Hence $t<1/4$ and $t\le4e/3$. The center belongs to one of the three nonzero colors.

We use the following elementary observation. If every point of a full lattice translate lies within distance $a$ of a fixed translate of a second lattice of minimum distance greater than $4a$, the first lattice is contained in the second as a group of translation vectors. Indeed, round an entire arithmetic progression with any lattice step $v$ to the target translate. All rounded increments are within $2a$ of $v$, so they are identical. Telescoping over arbitrarily many steps shows that the common increment is $v$.

In particular, take two scalar fibers at base distance $d$, with squared dilations $s,s'$. Work in the frame of the first and divide horizontal lengths by $\sqrt s$. Suppose
$$e=1-(2-d^2)/s<3/16,\qquad 1/2<s'/s<3/2.$$
The covering bound ensures $e\ge0$. Every point projected from the second fiber has the preceding distance property. Rounding to $H$ shows that its scaled translation vectors lie in $H$. The shortest ones have squared norm $2s'/s\in(1,3)$ and therefore have squared norm two. They generate the lattice and belong to $D_4$. Equal volumes now give $s'=s$ and the same translation lattice, with arbitrary relative shift subject to the distance constraint. Modulo that lattice the shift differs from a nonzero color by at most $4\sqrt{s}\,e/3$ in physical units.

## Going past the single-fiber cost

A horizontal projection from another fiber is within $R_i$ of a point in fiber $i$. Thus the base separation is at least $\max(r_i,r_j)$ for $r_i=\sqrt{2-R_i^2}$. The trace hypotheses imply $r_i\ge\sqrt{31/40}$ for those fibers. In the scalar case $M_i=s_i I$ we have $R_i^2=s_i$, $V_i=2s_i^2$. The single-fiber condition (1) becomes $s_i^2(2-s_i)\ge1$, valid from one to $(1+\sqrt5)/2$ and false immediately above. For $1<s_i<8/5$ it is strict.

Consider a scalar fiber with $8/5\le s\le5/3$, $r^2=2-s\in[1/3,2/5]$. Any neighbor at $d\le4/5$ must itself be scalar, since a trace-class neighbor requires $d\ge\sqrt{31/40}$. Its squared dilation $s'$ satisfies $2-d^2\le s'\le5/3$. We have $1/2<s'/s<3/2$ and $e=1-(2-d^2)/s\le23/125<3/16$. Thus the two lattices coincide up to shift. In particular the cut on the reference disk is at distance $d/2$ from its center.

**At most three near cuts.** For $d\le2/3$ the deficit $e$ is at most $1/15$. Relative to the reference lattice the neighbor has one of three nonzero colors with error at most $2\sqrt{s}/15$. If two neighbors have the same color, some two of their points have squared distance at most
$$ (4/3)^2+4(5/3)(2/15)^2<2,$$
which is impossible. There are at most three such neighbors.

**Every other cut stays at least $1/3$ away.** This holds through $d=4/5$ by equality of scales. For $d\ge4/5$, the inequality $r_j\le d$ places the cut at distance at least
$$ d/3+r^2/(6d)\ge4/15+5/72>1/3 $$
by monotonicity over this range. A cut of this kind subtending angle $\theta$ therefore retains at least the fraction
$$\frac{\sin\theta}{\theta}\ge\cos^2(\theta/2)\ge\frac{1}{3r^2}$$
of its sector. The first inequality follows from $\tan x\ge x$, and the second from the disk radius $r/\sqrt3$. An uncut sector retains at least the same fraction. This fraction is at least $5/6>3\sqrt3/(2\pi)$.

The near sectors occupy at most $\pi$ in total and retain a fraction at least $3\sqrt3/(2\pi)$. Using the weaker of the two estimates for a full half disk, the allocated area $A$ satisfies
$$ A\ge\sqrt3\,r^2/4+\pi/18,\qquad s^2 A>\sqrt3/2.$$
For the second inequality the logarithm of $s^2(\sqrt3(2-s)/4+\pi/18)$ is concave. At both $s=8/5$ and $5/3$, already $s^2((2-s)/2+3.14/(9\cdot(26/15)))>1$, using $\pi>3.14$ and $\sqrt3<26/15$.

**Density and equality.** All centers have a positive uniform separation in the plane. The allocation applies to the full family, with $V_i A_i\ge\sqrt3$ by (1) and the disk bound, or strictly greater by the preceding argument. Over each planar piece form the products with centered horizontal fundamental cells. These sets have disjoint interiors and uniformly bounded diameters by the trace bounds, using images of a fixed cell of $D_4$. Counting all centers whose balls meet a cube by enlarging the cube by a fixed margin gives the density bound since a six-ball of radius $1/\sqrt2$ has volume $\pi^3/48$.

If the base pattern and its metrics repeat under two independent periods, any strict cost repeats at positive frequency. This forces a strict loss by counting the complete periods in large planar squares and using $1/V_i$ points per unit horizontal volume up to lower-order boundary errors. For equality every metric must be $I$. Every center then has six equally spaced neighbors at distance one by the equality case of the disk allocation. This propagates a unit triangular lattice and leaves no room for extra centers. Applying the rigidity argument with $s=s'=1,d=1$ along its edges proves the necessity of a common translation lattice. No rigidity of a general nonperiodic packing is inferred from equality of a limsup alone.

## Scope

The comparison point is our [earlier Problem 54 submission #281](https://github.com/OpenRSI-Foundation/physics-commons/issues/281). Its stated regime includes independent layers with normalized covolume below $\sqrt5$ and squared dilations through $15/11$. The contact calculation overlaps that topic. Here the planar allocation uses no lower ratio constraint on its radii. Independent squared dilations extend to $5/3$, past the endpoint $(1+\sqrt5)/2$ for the single-fiber test. The last step uses the number of near cuts. As a diagonal example, entries $(1,1,1,19/10)$ give minimum squared norm two and volume $2\sqrt{19/10}>\sqrt5$ and can occur at widely spaced sites. The density bound applies to all allowed placements. It depends on complete fibers and does not settle arbitrary six-dimensional packings.
