# Two transverse sweeps for discontinuous scattering tensors with curved interfaces

Denis Titov · PC-90359

## 1. Result and relation to the earlier solution

For a unit vector $\xi$, put $P_\xi=I-\xi\xi^T$ and let $J_\xi D$ be the line integral of $P_\xi D P_\xi$ along $\xi$, as a function on the offset plane. Equality means equality almost everywhere on that plane for each specified direction. An axis $a$ gives the sweep $\xi\perp a$.

**Theorem 1.** Let $D$ be a bounded, compactly supported real symmetric matrix field on $\mathbb R^3$ with a globally subanalytic representative. Suppose $\det D=0$ almost everywhere. If $J_\xi D=0$ on each of the two complete sweeps about any two nonparallel axes, then $D=0$ almost everywhere.

This includes piecewise polynomial tensors on bounded semialgebraic regions, with arbitrary jumps. For the [listed problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90359) take $D=F-\widetilde F$. The rank is at most two even if the two partitions have no common faces. Hence the answer is **yes**. There is no conclusion about the signs of vector representatives.

Zhang and Cui already answered the listed question in [#3396](https://github.com/OpenRSI-Foundation/physics-commons/issues/3396). We use their potential, signed envelope and corner strategy [2]. Their proof uses quadratics on polygons and scaling at a corner. The new steps are a regular tilt, a finite set of ordered slopes in a strip and an argument that propagates a positive derivative. These allow variation within regions and curved interfaces simultaneously. Sections 6–8 give finite-direction results, conditional stability and the obstruction without a complexity bound.

We use the following standard facts about definable sets. In an o-minimal expansion of the reals one has finite cylindrical cell decompositions compatible with finitely many sets and functions, with any prescribed finite differentiability on cells. A definable subset of the line is a finite union of intervals and points. Finite fibers have a common bound on their cardinalities. A set with empty interior has lower dimension and measure zero. We use $\mathbb R_{\rm an,exp}$, which is o-minimal [4,5]. In particular an integral in one variable of a bounded globally subanalytic integrand cut down to a fixed compact interval is definable in this structure by the constructible integration theorem [3]. For semialgebraic functions we also use real quantifier elimination and the one-variable growth theorem [6].

## 2. Null equations and the vertical primitive

First a linear change reduces to the coordinate axes. For unit axes $a_1,a_2$, choose an invertible $L$ with $L^Ta_i=e_i$ and set $D'(x)=L^{-1}D(Lx)L^{-T}$. A beam in direction $\eta\perp e_i$ is sent to $L\eta/|L\eta|\perp a_i$. Transverse test vectors transform by $L^{-T}$, offsets by a nonsingular linear map of the quotient planes, and the length element by a constant. Thus vanishing transfers to $D'$. The determinant condition and the field class are preserved.

Here are the null equations of [1,2] in the needed regularity. Fourier transformation in offset gives the transverse block of $\widehat D$ at every frequency in the offset plane by Fubini. At frequency $(X,Y,Z)$ with $Z\ne0$, take beams parallel to $(0,-Z,Y)$ and $(-Z,0,X)$. Using transverse bases $(e_1,(0,Y,Z))$ and $(e_2,(X,0,Z))$ gives, by continuity also at $Z=0$ and then by Fourier inversion in distributions,
$$
D=\begin{pmatrix}0&c&-b\\c&0&-a\\-b&-a&2h\end{pmatrix},
\quad a_z=c_x,\quad b_z=c_y,\quad h_z=a_y=b_x .
\tag{1}
$$
The determinant condition is $c(ab-ch)=0$ a.e. Define
$$
w=\int_{-\infty}^z c(x,y,s)\,ds,\qquad
f=\int_{-\infty}^z (z-s)c(x,y,s)\,ds .
$$
Equations (1) and vanishing below the support give
$$
\nabla w=(a,b,c),\qquad f_z=w,\qquad f_{xy}=h .
\tag{2}
$$
Thus $w$ has a Lipschitz representative. Above the support it is horizontally constant, hence zero by horizontal support. There $f_{xy}=0$ and $f$ also has compact horizontal support, so $f=0$ there by integrating on rectangles. Use the continuous representative of $f$ obtained by integrating the Lipschitz $w$. It is Lipschitz, has $f_z=w$ everywhere, and for all $x,s,y,t,z$,
$$
|f(x,y,z)-f(s,y,z)-f(x,t,z)+f(s,t,z)|
\le H|x-s||y-t|,\qquad H=\|h\|_\infty .
\tag{3}
$$
One can first mollify (2) to justify both rectangle arguments. Both continuous representatives are definable. Indeed the two original integrals are definable by [3], agree with the representatives on a dense open definable set by piecewise continuity and a.e. equality, and extend continuously from it. Values of the original data on lower dimensional sets do not matter.

## 3. Tilting removes flat critical points

Choose $B>0$ with support strictly inside the box $(-B,B)^3$. Consider the continuous definable functions
$$
M_t(x,y)=\max_{\sigma=\pm1,\ |z|\le B}\{\sigma f(x,y,z)+tz\},
\qquad M=M_0 .
$$
In particular $|M_t-M|\le B|t|$. We claim that **$M_{xy}=0$ on a dense open definable set**, in the ordinary smooth sense there.

Discard a lower dimensional set of spatial points so that on the remaining open cells the functions are smooth enough ($C^3$ suffices), (2) holds classically and the determinant vanishes. The image of the discarded set under $(x,y,z)\mapsto(x,y,-\sigma w)$ is null, by local Lipschitz continuity. The image of points of the open cells with $c=0$ is also null, by the area formula or Sard's theorem on those cells. These images are definable. They cannot occupy an open set in the three parameters $(x,y,t)$.

On a dense union of open parameter cells choose a smooth maximizing height and a locally constant maximizing sign by definable choice and decomposition. If the height stays at a lid the value is independent of $x,y$. Otherwise the height is interior and solves $w=-\sigma t$. Outside the two discarded images for each sign, $c\ne0$. At fixed $t$ we have $z_y=-b/c$, so
$$
(M_t)_x=\sigma f_x,\qquad (M_t)_{xy}=\sigma(h-ab/c)=0 .
\tag{4}
$$
The computation works for a selected smooth branch even at a persistent tie.

It would be insufficient to pass from an a.e. identity for $M_t$ to an a.e. identity for the limit by uniform convergence alone. Instead decompose cylindrically with $(x,y)$ first and $t$ last, compatible with the good open set and with $t=0$. Above each open base cell the first open band directly above zero belongs to the good set, since the exceptional set has no interior. Its upper endpoint is positive and continuous there, or infinite. On every small closed rectangle inside the base cell, all sufficiently small positive tilts therefore have zero rectangular difference by (4). Pass to the limit on that fixed rectangle. Decomposing again for smoothness of $M$ proves the claim. In particular no regularity of the zero-height equation at tilt zero is required.

## 4. Slopes and switches

Except at finitely many fixed $y$ levels, $f_y(x,y,z)$ exists for **every** $x,z$. Indeed the difference quotients in $y$ are uniformly Lipschitz as functions of $(x,z)$ by (3) and the Lipschitz bound for $w$ in $y$. For each fixed point of a countable dense set of $(x,z)$ the derivative exists except at finitely many $y$, by definability. Off the union of those exceptions equicontinuity gives convergence at every $(x,z)$. The set of $y$ where even one derivative fails is definable by quantifiers and countable, hence finite.

At every other level choose a maximizing pair $(\sigma,z)$ for $M$ at the point under consideration. Fixing this pair gives a differentiable lower support along the vertical line in the base. Consequently
$$
M_y^-(x,y)\le \sigma f_y(x,y,z)\le M_y^+(x,y).
\tag{5}
$$
The one-sided derivatives exist by definability and Lipschitz continuity.

Decompose the base now with $y$ first and $x$ second. On any open band between graphs $x=g_j(y)$ where the regular identity in §3 holds, $M_y$ is one function $\beta_j(y)$ since each horizontal section of the band is an interval. Refine the finitely many $y$ intervals so that all the functions available on an interval are continuous, with fixed weak order including the zero function. Exclude the exceptional levels of (5) as well. For fixed $x$, outside finitely many values of $x$ corresponding to constant boundary graphs, the line meets the boundary graphs in finitely many points. This follows by one-variable monotonicity and further finite subdivision. Along that line the slope can switch only upwards in the ordered list as $y$ increases, by (5). Identical functions count as one entry. This assertion concerns the order of the branches, even when an individual function decreases.

## 5. A corner without homogeneity

Write $S=\overline{\{M>0\}}$, a compact definable set equal to the closure of its interior. Suppose an open boundary arc is neither horizontal nor vertical, shortening it so it is $x=g(y)$ with derivative bounded away from zero and infinity in absolute value. We may work on a still shorter regular arc, with one side interior and one exterior, and one adjacent inside band from §4. These choices follow by decomposing also for $S$ and its boundary. A one-dimensional boundary piece where both sides are interior would itself be interior, and one with both sides exterior is excluded by regular closure.

For a point just inside, put $d=|x-g(y)|$. Shifting horizontally towards the exterior by $2d$, and vertically in the direction moving the graph past the point by more than $d$, produces a rectangle whose three other corners are exterior. Its sides are $O(d)$, uniformly on a shorter arc. Inequality (3) gives $M=O(d^2)$ at the point. For each interior parameter $y_0$ of the arc, start at $x=g(y_0)$ and vary $y$ into the inside band. Since $d=O(|y-y_0|)$, the inward derivative at the boundary is zero. This derivative is the limiting slope $\beta_j(y_0)$ of that band by the mean value theorem. Thus $\beta_j$ vanishes along a whole interval. Integrating from the graph along lines of constant $x$ makes $M$ identically zero on an inside open strip, impossible in $S$.

The boundary therefore consists of finitely many horizontal and vertical segments and points, by definable cell decomposition and monotonicity. The grid through their endpoints and isolated points represents $S$ as a union of closed rectangles. If it is nonempty, use the lowest occupied rectangle in its leftmost occupied column. Translate its lower left corner to $(0,0)$. In a sufficiently small square $[0,r]^2$, $M$ vanishes on both adjacent axes and the open square is in $S$. In particular (3) gives
$$
0\le M(x,y)\le Hxy .
\tag{6}
$$
Choose $r$ so $(0,r)$ is in a single ordered slope interval of §4. For arbitrarily small positive nonexceptional $x$, there is a positive value at some $0<y<r/3$ by density of $\{M>0\}$ in the square. Thus there is a positive slope before $r/3$. By (5) and the ordering, the slope stays at least the smallest strictly positive branch on $[r/2,2r/3]$ except at finitely many switches. That branch has a positive minimum there independent of $x$. Integrating contradicts (6) as $x\to0$. This also covers the case where the ordered list has no positive branch, since then no initial increase is possible. Hence $S$ is empty. $f=0$ now gives, by (1)–(2), $D=0$. This proves Theorem 1.

## 6. Finitely many directions

A direction here is unoriented. Each direction still includes almost every offset and the full transverse matrix.

**Theorem 2.** In any fixed globally subanalytic family of fields as in Theorem 1 with common support box and common bound, some finite number of distinct directions in each sweep suffices, with *any* choice of that many directions. For piecewise polynomial fields of degree at most $d$ on polyhedra, a sufficient number per sweep is
$$
Q=(V-1)(d+3)+2
\tag{7}
$$
if at most $V$ distinct vertices occur in total in the two lists of convex cells, with $V\ge4$. One may first split nonconvex cells into finitely many convex ones and count the resulting vertices. No bound is needed on vertices generated by common refinement. For a single difference use just its list.

To prove the family statement, the set of directions with zero data is definable in parameters and angle charts by [3]. Indeed integrate the bounded field in a fixed range covering its support, use semialgebraic orthonormal detector frames on finitely many charts, and test if the offsets with nonzero data have dimension less than two. On either circle if there are infinitely many zero directions there is a whole interval. For each integer $\ell\ge0$ the moments of the data against $(u\cdot r)^\ell$ with transverse $u$ are integrals of $(u\cdot x)^\ell P_\xi D(x)P_\xi$ over space. With $u$ a fixed linear combination of the axis and its cross product with the unit beam, these are trigonometric polynomials. Vanishing on an interval implies vanishing throughout the sweep. For every beam, moments determine its compactly supported data by polynomial density and polarization. Thus a sweep is either zero everywhere or has only finitely many zero directions. Uniform finiteness applied to the latter fibers, followed by Theorem 1, proves the assertion.

For (7), take a chart of directions containing all chosen beams, represented by nonunit $b=b_0+\lambda b_1$ in the sweep plane for a basis $b_0,b_1$. Test on both sides of the tensor with the basis consisting of the axis and its cross product with $b$. Take $u$ any fixed linear combination in that same basis. The scalar moment above is then a polynomial in $\lambda$ of degree at most $\ell+2$. Use $\ell=0,\ldots,(V-1)(d+3)-1$. The $Q$ zeros suffice, and continuity covers the missing direction using unit beam frames.

Thus the moments in this range vanish at every beam. For any beam, transverse test pair and fixed nonzero transverse $u$, push the scalar spatial measure forward by $x\mapsto u\cdot x$. Between consecutive projected vertex values it has a polynomial density of degree at most $d+2$. Indeed the section of each convex cell has vertices affine in the level on the crossing edges, with fixed cyclic order in the interval. Triangulate by a fan, use a fixed reference triangle and the oriented area factor of degree at most two, and divide by the constant $|u|$. The statement also holds for tied vertex levels, ignoring the finitely many endpoints. A nonzero density of this form has at most $(V-1)(d+3)-1$ sign changes, counting switches across gaps. A polynomial with one simple root at each change, chosen in a gap if necessary, has nonzero integral against it after a sign choice. This contradicts the moment vanishing. Hence all such pushforwards vanish, giving the complete data as above. Apply Theorem 1.

## 7. Conditional stability in raw data

**Theorem 3.** Fix a support box and entry bound. Partition the box by signs of at most $s$ polynomials of degree at most $b$, allowing arbitrary coefficients. On each sign region take a symmetric polynomial field of degree at most $d$, with $\det D=0$ a.e. For sufficiently many fixed distinct beams on each of the two sweeps as in Theorem 2, there are constants $C,\alpha>0$ depending only on the class and beams such that
$$
\|D\|_{L^2(\mathbb R^3)}\le C\left(\sum_{\xi}\|J_\xi D\|_{L^2(\xi^\perp)}^2\right)^{\alpha/2}.
\tag{8}
$$
The matrix norm is Frobenius. This uses no interface separation and no coefficient bounds on the polynomials. A pair of bounded material fields is covered by combining the two sign tests. The assertion is for fixed complexity and geometry of observations. It gives no numerical exponent or stability constant.

Here are details since exact parameter volumes need not be semialgebraic.

1. The class is sequentially compact in $L^2$. Fill unused tests by constants, allowing a zero test. Along a subsequence each test is identically zero or normalized to unit coefficient norm with a nonzero polynomial limit. Away from the null union of zero sets of the nonzero limits, signs eventually stabilize pointwise. Each limiting sign pattern with nonempty interior contains a ball on which the signs stabilize uniformly after shrinking the ball. On it the field bound controls polynomial coefficients by finite-dimensional norm equivalence. Extract a common subsequence for these finitely many patterns. Other patterns may be set to zero in the limit. Bounded convergence and a.e. preservation of singularity prove the claim. Every fixed data map is bounded $L^2$ to $L^2$ on the box by Cauchy–Schwarz along chords.

2. These fields form a semialgebraic family. An a.e. condition can be tested by absence of interior in its failure set. One may set exceptional values to zero. For fixed beams their line integrals are semialgebraic as functions of parameters and offset. Decompose the line at the ordered polynomial roots and integrate each polynomial on intervals. Identically zero tests along a line give fixed zero signs. Frames and a containing offset square are fixed.

3. For a nonnegative bounded semialgebraic function $g$ on a fixed box of dimension $k$, rescale domain and range to the unit cube and $[0,1]$. Put $B_0(g)=g$ for a scalar, and recursively set
$$
B_k(g)=\sup_{0<h\le1} h B_{k-1}\left(x'\mapsto
|\{t\in[0,1]: g(x',t)\ge h\}|\right).
$$
The inner lengths are semialgebraic by decomposition in one variable, and so is each supremum by quantifier elimination. Induction gives
$$
B_k(g)\le\int g\le C_k B_k(g)^{2^{-k}}.
$$
For the upper bound use $\int g\le h+C_{k-1}(B_k(g)/h)^{2^{1-k}}$ with $h=\sqrt{B_k(g)}$, taking a limit for zero.

4. Apply this to squared field and data norms, rescaled by fixed bounds. Let $U$ be the field proxy and $V'$ the sum of the data proxies. The supremum of $U$ for $V'\le t$ is a bounded semialgebraic function. It tends to zero at zero. Otherwise compactness would give a nonzero limit whose fixed data vanish by step 3, violating Theorem 2. One-variable semialgebraic growth gives a bound $C't^\beta$ with some $\beta>0$ near zero, extended over the bounded range by increasing $C'$. Applying step 3 on both sides gives (8).

## 8. Why complexity matters

For any finite set of beam directions $\xi_i$, take a small cube with a constant nonzero positive rank-one field. Form all translates by subset sums of vectors $t_i\xi_i$. Choose the positive lengths successively larger than twice the sum of the preceding lengths and take the cube sufficiently small, so the translates are disjoint. A common scaling fits them in any prescribed box with interior. The even and odd subsets give two distinct admissible fields. In direction $\xi_i$, toggling index $i$ pairs identical line integrals. Thus there is no universal finite schedule for unrestricted polyhedral complexity.

## References

1. N. M. Desai and W. R. B. Lionheart, [transverse ray transform from three axis data](https://arxiv.org/abs/1511.05305), especially §6 on the two-axis kernel.
2. X. Zhang and Z. Cui, [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3321), [supporting note](https://github.com/DelicateNorman/two-axis-scattering/blob/8d0c159a169546ce428b447e3a4da897961b20a1/proof.md) and [polyhedral uniqueness proof](https://github.com/DelicateNorman/pc-90359-axes/blob/5e63638cf01a6146997238e2640843a080f9208a/submission/proof.md), §§1–5.
3. R. Cluckers and D. J. Miller, [stability under integration of constructible functions](https://arxiv.org/abs/0911.4373), Theorem 1.3.
4. L. van den Dries, [Tame Topology and O-minimal Structures](https://www.cambridge.org/core/books/tame-topology-and-o-minimal-structures/7AC940248AF2B05DA4D33E4FB05C97A2), Cambridge University Press, 1998. See also [cell decomposition notes](https://wp.math.berkeley.edu/model-theory/2024/10/30/cell-decomposition/).
5. L. van den Dries and C. Miller, [On the real exponential field with restricted analytic functions](https://doi.org/10.1007/BF02758635), Israel J. Math. 85 (1994), 19–56. See also the [correction](https://doi.org/10.1007/BF02762093) in volume 92 (1995), 427.
6. J. Bochnak, M. Coste and M.-F. Roy, [Real Algebraic Geometry](https://doi.org/10.1007/978-3-662-03718-8), Springer, 1998.
