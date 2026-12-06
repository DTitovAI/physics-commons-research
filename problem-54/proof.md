# The six-dimensional density bound for independently deformed lattice layers

## Theorem

Normalize the minimum distance to $\sqrt2$, so that the balls have radius $1/\sqrt2$. In an orthogonal splitting $\mathbb R^4\oplus\mathbb R^2$, suppose the entire center set is a union of full layers

$$
 \bigcup_i (x_i+\sqrt{u_i}\Lambda_i)\times\{p_i\}.
$$

Here each $\Lambda_i$ is a four-dimensional lattice with shortest length $\sqrt2$ and covolume $v_i<\sqrt5$, and $1\le u_i\le 15/11$. The set is a packing. The offsets, orientations, lattice shapes, scales and planar locations may vary independently subject to these conditions. There need be no common nonzero period, even in the horizontal directions.

**Then the upper packing density is at most $\pi^3/(48\sqrt3)$, sharply.** If the weighted planar set $(p_i,2/(u_i^2 v_i))$ is periodic of rank two, equality requires a unit triangular base, all layers translates of the same unscaled $D_4$ in a common orientation, and a proper coloring by the four classes of $D_4^*/D_4$, up to an overall translation. Conversely such colorings attain equality.

This is a partial upper bound for Problem 54. It does not address general center sets. The hypotheses permit *different* full lattices above different base points. The usual fixed-$D_4$ projection argument alone no longer suffices because the covering radius, projected exclusion distance and weight per point now vary.

## 1. A quantitative four-dimensional reduction

Put $D_4=\{z\in\mathbb Z^4:\sum z_i\text{ even}\}$. For any normalized layer lattice $\Lambda$ as above there is an invertible map $A$ with $\Lambda=A D_4$ such that, writing $G=A^TA=I+H$, $s=\mathrm{tr}\,H$, one has

$$
 0\le s<2/5,\qquad
 -sI/2\preceq H\preceq 3sI/2,\qquad
 \sqrt{\det G}\ge (1+s)(1-s/2)=:D(s).
 \tag{1}
$$

**Finding a path.** The classical classification of four-dimensional perfect forms gives just $D_4,A_4$ up to similarity (see [the complete table in dimension four](https://www.math.rwth-aachen.de/homes/Gabriele.Nebe/LATTICES/perfect.html)). At the chosen normalization their covolumes are $2,\sqrt5$. Here is why a suitable coordinate system exists even for imperfect forms.

Start with the Gram form in any integral basis. Impose $z^T Q z\ge2$ for all nonzero integral $z$. At a nonperfect form, the active matrices $zz^T$ fail to span the symmetric matrices. Choose a nonzero symmetric perturbation $K$ annihilating all active constraints, with sign chosen so $\mathrm{tr}(Q^{-1}K)\le0$. Along $Q+tK$ strict concavity of log determinant implies strict decrease for $t>0$ as long as positive definite. The relative perturbation has a negative eigenvalue, hence a finite singular endpoint. The admissible segment must stop earlier, since disjoint balls of radius $1/\sqrt2$ give a positive lower bound on covolume. On any compact subsegment of positive definite forms only finitely many integral vectors can even approach equality. Consequently there is a positive first time a new constraint binds. It is independent of the old ones since its derivative is nonzero. Repetition terminates in at most ten such increases of rank. Covolume never increases, so the endpoint is $D_4$.

Use a single fixed basis change on the entire reversed path so its initial metric is identity on $D_4$ (identify the final integral basis of the descent with a basis of $D_4$). All these metrics are admissible on $D_4$ and have covolume $2\sqrt{\det G}<\sqrt5$. The metric at the opposite end realizes $\Lambda$ up to isometry.

**The root inequalities.** Writing $d_i=H_{ii}$, the roots $e_i\pm e_j$ give $d_i+d_j\ge 2|H_{ij}|$. Summing gives $s\ge0$, with equality only at $H=0$. When $s>0$ divide $H$ by $s$. Its trace-one diagonal is in the convex hull of permutations of

$$
 (1,0,0,0),\qquad (-1/2,1/2,1/2,1/2).
$$

In fact a nonnegative diagonal is immediate. If one entry is $-a<0$, all others are at least $a$ and $2a\le1$. Subtract $2a$ times the matching second vector, leaving a nonnegative vector of sum $1-2a$. The boxes for the off-diagonal entries lift this convex decomposition: their half-widths $(d_i+d_j)/2$ add linearly, so use the same relative position within each interval in all components, and then split each box into its corners.

There are $8\cdot2^3=64$ candidate matrices since each box has three nonzero widths. Their spectra are $(3/2,-1/2,0,0)$ or $(1,1,-1/2,-1/2)$. For the first diagonal pattern the nonzero edges form a star with signed weights $1/2$, reduced by sign changes to equal weights. For the second pattern they form a signed triangle on the three positive diagonal entries. Its edge-sign product determines whether the off-diagonal triangle is conjugate to all positive or all negative weights. These give the stated spectra directly.

This proves the spectral bounds. For $0\le s\le2/5$ every candidate metric is positive definite. Concavity of log determinant bounds $\det G$ below by the smaller candidate determinant, namely $D(s)^2$, since

$$
 (1+3s/2)(1-s/2)-D(s)^2=s^3(2-s)/4.
$$

If the path ever reached $s=2/5$, its covolume there would be at least $2(7/5)(4/5)=56/25>\sqrt5$. It cannot cross that value by continuity. This proves (1).

## 2. Covering with the same parameter

The squared covering radius of $A D_4$ satisfies

$$
 \rho^2\le b:=\mathrm{tr}(G)/4=1+s/4 .
 \tag{2}
$$

To see the cells being used, take a unit coordinate cube. The convex hull of its even-sum vertices is a regular four-dimensional cross-polytope centered at the cube center with orthonormal axes. The cut-off corners at odd vertices lie in the cross-polytopes with coordinate axes centered at those odd vertices. More explicitly, the four opposite pairs of retained corners relative to the cube center are $\pm v_j$, where the $v_j$ are orthonormal sign vectors divided by two. In the inequalities $(\sum\epsilon_j v_j)\cdot x\le1$ about the center, the sixteen normals are the eight $\pm 2 e_i$ and the eight sign vectors pointing to excluded corners. Thus any point of the cube outside that hull has $\ell^1$ distance at most one to an excluded corner. Both kinds of cross-polytopes have vertices in $D_4$. This description also shows that at $G=I$ the points at distance exactly one from $D_4$ are precisely odd-sum integers and all half-integer vectors in $(1/2,\ldots,1/2)+\mathbb Z^4$.

For the metric estimate, express a point relative to a cell center as $x=\sum t_jv_j$ with $\sum|t_j|\le1$. Let $\ell_j=v_j^TGv_j$, $m=\min\ell_j$ and $\lambda_*=\lambda_{\min}(G)$. Place mass $|t_j|$ at the corresponding signed vertex and split the unused mass equally between the opposite vertices on a minimum-length axis. The barycenter is $x$. Hence the nearest squared distance in the transformed cell is at most the mean

$$
 m+\sum_j|t_j|(\ell_j-m)-x^TGx
 \le m+\sum_j\frac{(\ell_j-m)^2}{4\lambda_*}
 \le m+\frac14\sum_j(\ell_j-m)=b.
$$

The first inequality completes squares. The second follows from $\ell_j-m\le2s\le1-s/2\le\lambda_*$. In the identity metric the mean is $1-|x|^2$, so only cell centers can be holes of radius one, as used above.

## 3. A planar weighted exclusion estimate

For each layer take its own parameter from (1) and define

$$
 w_i=\frac{2}{u_i^2v_i},\qquad r_i^2=2-u_i b_i .
$$

Then $1/2\le r_i^2\le1$. Taking any site of a second layer and using the covering bound in the first, then interchanging layers, gives

$$
 |p_i-p_j|\ge\max(r_i,r_j).
$$

In particular projections cannot coincide. Adjoin dummy points of weight zero and radius one at distances at least one from every existing point until maximal (a maximal separated extension suffices). The enlarged set has covering radius at most one and separation at least $1/\sqrt2$. Every planar Voronoi cell is a bounded polygon contained in the unit disk about its site and contains the concentric disk of radius $r_i/2$. A cell of $n$ sides has area at least $r_i^2 f(n)$, where

$$
 f(n)=n\tan(\pi/n)/4,\qquad f(6)=\sqrt3/2,\qquad F(n)=f(n)/f(6).
$$

Indeed move supporting lines in to tangency and apply convexity of tangent to the half-gaps between consecutive outward normals. Equality requires a regular polygon centered at the site.

We claim for every cell

$$
 r_i^2 F(n)\ge w_i+(6-n)/30 ,
 \tag{3}
$$

strictly except possibly for real sites with $n=6$, $s_i=0$ and $u_i=1$. For a dummy the claim follows immediately from the bounds below. For a real site drop subscripts. Write $z=ub\in[b,3/2]$ and $C=b^2/D(s)$. By (1),

$$
 w\le C/z^2,\qquad C=1+\frac{9s^2}{16D(s)}\le121/112 .
$$

The last expression increases up to $s=2/5$ since $2D-sD'=2+s/2$. The function $(2-z)F(n)-C/z^2$ is strictly concave in $z$, so check the endpoints.

* At $z=b$, $(2-b)D(s)-1=s(2-5s+s^2)/8\ge0$, strictly for $s>0$. The remaining term $(2-b)(F(n)-1)$ is at least $(6-n)/30$. For $n<6$ use $2-b\ge9/10$, and for $n>6$ use $2-b\le1$ together with $F(n)<1$.
* At $z=3/2$ we have $\tfrac12 F(n)-121/252>(6-n)/30$.

For clarity, the numerical comparisons here use the following rational bounds, in order for $n=3,4,5,6,7,8$ and $n\ge9$:

$$
 F(3)=3/2,\quad F(4)>1.15,\quad F(5)>1.048,\quad F(6)=1,\quad
 F(7)>0.97,\quad F(8)>0.95,\quad F(n)>0.90\ (n\ge9).
$$

Use $\tan^2(\pi/5)=5-2\sqrt5$ and for $n=7,8$ use $\tan x\ge x+x^3/3+2x^5/15$ (successively integrate $1+\tan^2 x$ starting at $\tan x\ge x$). For the tail use $\tan x>x$. Monotonicity follows from that of $\tan x/x$. The exact arithmetic in [verify.py](verify.py) checks both endpoint comparisons including the tail.

## 4. From local cells to upper density

Take all centers in a planar square of side $R\ge1$. Their cells lie in its unit enlargement. The side-neighbor graph is simple and planar, counting neighbors only for shared sides, including in degenerate diagrams. Interior edges contribute at most $6N$ to the degree sum for $N$ selected sites. Edges leaving the square contribute $O(R+1)$ because neighbors are at distance at most two, degrees are uniformly bounded by separation, and only $O(R+1)$ sites lie within two of the boundary. Summing (3) therefore gives, uniformly in the square's location,

$$
 \sum_{p_i\text{ in square}} w_i\le R^2/f(6)+O(R+1).
$$

A horizontal four-cube of side $R$ contains at most $R^4/(u_i^2v_i)+O((R+1)^3)$ sites from any one projected layer. Indeed the image of a fixed fundamental cell of $D_4$ under $\sqrt{u_i}A_i$ has uniformly bounded diameter by (1), so one may count its translates in a fixed enlargement. There are $O((R+1)^2)$ layers. For a product six-cube the center count is consequently at most $R^6/(2f(6))+O(R^5)$ uniformly. This also gives the same leading bound for arbitrarily oriented large cubes: cover by aligned grid cubes of side $\sqrt R$ meeting the region. Their total volume is at most $(R+O(\sqrt R))^6$, and the relative count error is $O(R^{-1/2})$. Enlarge by one ball radius to bound covered volume along the boundary. Multiplication by the ball volume $\pi^3/48$ proves the theorem, with density invariant under rescaling to unit balls.

## 5. Equality with periodic weighted projection

For a periodic weighted projection, add dummy points periodically on a sufficiently large multiple of a period torus (including the repetitions of each added point). Apply the cell estimate and degree bound per period. Equivalently take growing squares as above. A strictly positive recurring cell surplus rules out equality. Here the surplus is cell area divided by $f(6)$ minus $w_i+(6-n_i)/30$, so it is periodic even when the individual metrics are not. In particular no dummies remain, all cells are regular hexagons of inradius $1/2$, and (3) forces every layer to be an unscaled isometric copy of $D_4$. Adjacent sites of this triangular base have distance one.

Fix one such neighboring pair. Subtract the first offset and identify its horizontal lattice with $D_4$. Every horizontal site of the second must be a deep hole of the first. By Section 2 these lie in $D_4^*\setminus D_4$, the three nonzero classes of the dual quotient. Differences show that the second lattice is contained in $D_4^*=\mathbb Z^4\cup((1/2,\ldots,1/2)+\mathbb Z^4)$. Within this dual only the points of $D_4$ have even squared norm (a half-integer vector has odd squared norm). The second lattice has even norms and covolume two, hence is exactly $D_4$. Connectivity propagates this to all neighbors. Offsets give the asserted coloring. Conversely any proper coloring works since the next planar distance is $\sqrt3$, and the horizontal density per layer and base point density attain both bounds.

## 6. Independent equality control

In unit triangular basis coordinates $(i,j)$ color by $i+2j\bmod 3$ and use horizontal shifts $0,e_1,(1,1,1,1)/2$ respectively. All six neighbor differences change color. The color kernel has basis $(1,1),(-1,2)$ of index three. Use horizontal basis $e_1-e_2,e_2-e_3,e_3-e_4,e_3+e_4$, then scale all six directions by $\sqrt2$ for unit balls. The three motif representatives use base coordinates $(0,0),(1,0),(0,1)$ before the basis change. Twice the second motif class is missing, so this center set through the origin is not a lattice. The resulting period Gram determinant is $1728=192\cdot3^2$. The official checker verifies the example only. The new assertion submitted for reading is the upper bound with independently varying layers.
