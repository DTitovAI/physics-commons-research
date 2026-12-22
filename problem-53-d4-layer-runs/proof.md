# A D5 density obstruction for independently distorted layers

This is a partial exclusion for [Problem 53](https://openrsi.foundation/openrsi-physics/#task-frontier-d5-packing), which asks for a strictly denser periodic example. No such example is claimed. For background see [Cohn and Rajagopal](https://arxiv.org/html/2412.00937v3#S4.SS1) and [Salmon](https://arxiv.org/html/2607.25254v1) on layered constructions and aligned fibered packing. We allow independent changes of shape, orientation and translation of each full four-dimensional layer. The four-dimensional calculation below is shared with the companion planar-base analysis for Problem 54. The one-dimensional argument here gives a larger range of admissible distortions.

## Theorem

Take a packing at minimum distance $\sqrt2$ in $\mathbb R^4\times\mathbb R$ consisting of layers $(b_i+B_iD_4)\times\{p_i\}$ at distinct heights. Use invertible $B_i$. Let $M_i=B_i^TB_i$ and $u_i=\operatorname{tr} M_i-4$. The following cases may be mixed freely across heights.

* a general metric with $u_i\le37/50$,
* a diagonal metric with $u_i\le5/2$, or
* a scalar metric $M_i=s_i I$ with $1\le s_i\le2$, including the upper endpoint.

Then upper density cannot exceed $\pi^2/(15\sqrt2)$. If the successive spacings and metrics are periodic, equality forces all spacings to be one and all fibers to be undistorted translates of one common lattice after a global rotation.

The density argument below uses a target height allowance of $2/V_i$ for each layer, where $V_i$ is its horizontal volume per point. Let $R_i$ denote its covering radius. If $r_i=\sqrt{2-R_i^2}$, the distance between two heights is at least $\max(r_i,r_j)$ by projecting a point of one layer to the other and then reversing the roles. A scalar metric means an arbitrary orthogonal image scaled by $\sqrt{s_i}$. At $s_i=2$ the lower bound on the gap from this layer alone vanishes. The proof uses several neighboring layers together.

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

## Paying for a run of close layers, including squared dilation two

A scalar layer has $M=sI$, $V=2s^2$, $R^2=s$. Call such a layer high if $19/10\le s\le2$. All other permitted layers are called low. For a low layer the individual estimate $V r\ge2$ holds, strictly unless $M=I$. For scalar layers up to $19/10$ this follows by log concavity of $s^4(2-s)$ and its endpoint values. We will pay a high layer a length $c=1/s^2$ even at $s=2$, where its individual $r$ vanishes.

Take any finite list in height order. Each low layer forms a singleton block with demand $F=r$. Group consecutive high layers into maximal runs with internal gaps $g<3/5$. A low layer cannot lie within $3/5$ of a high layer. Indeed, for the two trace classes $r\ge\sqrt{3/8}>3/5$. For another scalar layer at such a gap, $s'\ge 2-g^2>41/25$. Taking the high layer as reference gives $e\le g^2/2<9/50$ and $1/2<s'/s<3/2$, so the preceding rigidity argument applies. In particular the scale and lattice are constant in each high run. In its common horizontal frame each step changes color by a nonzero class, up to an error of norm at most
$$4(g^2-(2-s))/(3\sqrt{s})\le 4g^2/(3\sqrt{s}).$$
Here and below, adding colors means adding representatives modulo the common translation lattice, with lengths scaled by $\sqrt{s}$.

**Four gaps.** Any four consecutive internal gaps have sum $L>10/9>4c$. Otherwise among the five accumulated colors two coincide. The corresponding layers would have points with squared distance at most
$$L^2+\left(\frac{4(3/5)L}{3\sqrt{s}}\right)^2\le (10/9)^2(1+16/(25\cdot1.9))<2.$$
The same bound shows that a subrun of span at most $10/9$ has distinct accumulated colors.

For a run of $n$ high layers and span $W$ put $F=\max(0,nc-W)$. From either end retain the first $m$ layers, where $1\le m\le4$ and $n-m$ is divisible by four. Denote their span by $w$. If $F>0$, removing successive blocks of four gaps from the opposite end gives
$$F\le mc-w\le mc-(m-1)\sqrt{2-s}.\tag{3}$$
We show that at every interface with at least one high run the gap $d$ strictly exceeds half the sum of the two demands.

**A potentially expensive end.** Suppose instead $2d\le F+F'$ and take the larger demand $F$. A low layer has $r\le d$, so we may choose a high run with $F\ge d\ge3/5$. In (3) only $m=3,4$ are possible. Also $s>99/50$. Indeed the maximum over $m$ of the last expression is attained at $1$ or $4$, and $4/s^2-3\sqrt{2-s}$ increases on $[19/10,99/50]$ by differentiation and stays below $3/5$. In particular $c<0.2551$.

For the $m$ layers facing the interface we have $d+w\le mc$, so $w<0.421$. Their colors are distinct. They differ from translates of $m$ distinct cosets of $\sqrt s D_4$ in a translate of $\sqrt s H$ by shifts bounded by
$$E=\frac{2w^2}{3\sqrt{s}}\le 0.48w^2.$$
In fact the accumulated error path has length at most $4\sum g^2/(3\sqrt s)$ on these layers. Translate the ideal lattice by the midpoint of this path in arclength.

For clarity, $H$ is a rotated $D_4$ scaled by $1/\sqrt2$. The map with two diagonal blocks $\frac12\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)$ sends $D_4$ onto $H$ by entry parity and volume. Thus the ideal lattice has cross cells of radius $R=\sqrt{s/2}$. Each pair of opposite vertices has one color, and distinct axes have different colors, by the squared norms two and one before scaling by $\sqrt s$.

**Four at the end.** Suppose $m=4$. Set $P=4c$. Take the horizontal projection of a point in the next layer across the gap and let $x$ be its displacement from an ideal cross-cell center. Write $T=|x|^2$ and $M_*=\max|x_k|$ in the cell frame. The squared distance to every ideal vertex must be at least $2-P^2-2\sqrt2 E$, since every actual vertical separation is at most $P$ and the horizontal errors are at most $E$. For the color facing the gap the stronger lower bound $2-(P-w)^2-2\sqrt2 E$ holds.

We have $T\le RM_*$ by the cross cell. The nearest vertex has squared distance $R^2+T-2RM_*\le R^2-T$, giving $T\le\Delta=R^2+P^2-2+2\sqrt2 E$. In the facing color one vertex is at squared distance at most $R^2+T$. Consequently
$$(2P-w)w\le 2\Delta.$$
But $P^2-1\le(9/4)(2-s)$ by the derivative bound for $16/s^4$, and $w\ge3\sqrt{2-s}$. Thus $\Delta\le(1/4+1.36)w^2$. This is impossible since $0<w<0.421$, $P\ge1$ and $2-0.421>3.22\cdot0.421$. Distinct heights ensure $w>0$.

**Three at the end.** Now $m=3$, $d+w<0.766$, $w<0.166$, $E<0.014$. Every projected point of the neighboring layer is at distance at least $\sqrt{2-0.766^2}-0.014>1.17$ from the three occupied ideal colors. The nearest ideal lattice point is at distance $t\le R\le1$ and belongs to the missing color. In fact $t<0.4$. For a displacement $z$ of length $t$, the support in the unit directions of $H$ is $\max(\|z\|_\infty,\|z\|_1/2)\ge t/\sqrt2$ since $\|z\|_\infty\|z\|_1\ge t^2$. All these unit steps change the color. Some occupied ideal point therefore has squared distance at most
$$s+t^2-\sqrt{2s}\,t\le 2+t^2-2t.$$
The last inequality uses monotonicity in $s$ on the range in question. For $0.4\le t\le1$ this is at most $1.36<1.17^2$.

Rounding to the missing color forces the neighboring translation lattice into the common one, since $\sqrt{2s}>4(0.4)$. Its volume is at most eight by the scalar range or the trace bound $V\le2(1+u/4)^2$. This is less than twice $2s^2$, and all low layers have smaller volume than $2s^2$. Thus it is a high layer with the same lattice and scale.

Now $F'\ge 2d-F\ge1.2-3c>c$, so the neighboring high run has at least two layers. Its first gap $g<3/5$ changes the missing color by a nonzero class with error at most $4g^2/(3\sqrt s)<0.343$. The second layer therefore matches one of the first three colors to within $0.4+0.343+0.014=0.757$ horizontally. Applying (3) from this interface to the second run, its retained span is at least $g$ and $F'\le4c-g$. The vertical distance is at most $d+w+g\le7c-d<1.186$. This contradicts $0.757^2+1.186^2<2$, proving the interface bound.

**Density.** Enlarge each block's height interval by $F/2$ at both ends. These intervals have disjoint interiors, also at low-low interfaces since $d\ge\max(r,r')$. Their lengths cover the sum of the required widths, counting $2/V_i$ per layer. All end enlargements are uniformly bounded. There are finitely many heights in each bounded interval since the covering radii are bounded and the full packing is separated. Thus in any interval of length $h$ we have $\sum_i 1/V_i\le h/2+O(1)$. Uniformly bounded centered fundamental cells show that the number of centers in a cube of side $h$ aligned with the splitting is at most $(h+O(1))^4(h/2+O(1))$. The same density bound holds in any cube orientation by covering a large cube with aligned cubes of side the square root of its side length, so the boundary waste is of lower order.

For periodic metrics and gaps, a repeated low layer with strict individual cost or a repeated strict interface loses positive density. A single infinite high run with all gaps short loses density by the four-gap bound. This proves that equality in the stated periodic setting requires only unit-scale layers and unit gaps. The short-gap rigidity argument at $s=s'=1$, $d=1$, gives identical translation lattices throughout.

The five-ball of radius $1/\sqrt2$ has volume $2\pi^2/(15\sqrt2)$. Multiplication by the bound $1/2$ on center density gives the claimed $\pi^2/(15\sqrt2)$.

## Range and scope

For a single scalar layer the sufficient test $s^4(2-s)\ge1$ fails at $s=2$. The argument using runs extends through this endpoint. The proof needs full layers. In particular it uses entire arithmetic progressions in the imposed lattice and all four colors at a tight four-layer end.

Our [earlier column result #403](https://github.com/OpenRSI-Foundation/physics-commons/issues/403) fixes projected sites in a common scaled dual lattice and can allow vacancies. The present theorem uses full layers with no such common projection. For example take unit-scale $D_4$ layers at gaps $\sqrt2$ with alternating shifts $0$ and $\sqrt2\, e_1$. Their projection contains differences generating a nondiscrete group on that line, impossible inside any one lattice. Our [#404](https://github.com/OpenRSI-Foundation/physics-commons/issues/404) and Bo Chen's [#772](https://github.com/OpenRSI-Foundation/physics-commons/issues/772) concern cubic cells. Parts of the four-dimensional contact calculation also occur in our [#281](https://github.com/OpenRSI-Foundation/physics-commons/issues/281) on six dimensions. The four-gap and endpoint estimates are specific to the line base.
