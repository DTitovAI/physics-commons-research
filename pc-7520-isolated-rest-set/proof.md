# Helicity when the rest set is isolated as an invariant set

## 1. Statement

Let $M$ be a closed oriented smooth three-manifold with smooth positive volume form $\mu$. For $X,Y$ smooth, suppose $\iota_X\mu=d\alpha$ and $\iota_Y\mu=d\beta$. Suppose an orientation- and volume-preserving homeomorphism $h$ conjugates their flows $\phi,\psi$ with time unchanged. Put $Z=X^{-1}(0)$.

**Theorem.** Suppose there is a neighborhood $U$ of $Z$ in which the only complete trajectories staying in $U$ in both time directions are the constant ones. Then
$$
                 \int_M\alpha\wedge d\alpha=\int_M\beta\wedge d\beta .
$$
In particular this holds if all zeros of **one** of the fields are nondegenerate. No modulus of continuity is required of either map. The allowed twisting is unrestricted even locally in the moving region.

Indeed, at a nondegenerate zero the linearization has trace zero and nonzero determinant. In real dimension three an imaginary eigenvalue pair would force a zero third eigenvalue. For the hyperbolic linearization $A$ split into its real stable and unstable subspaces. The quadratic form
$$
       Q(v)=\int_{-\infty}^0|e^{tA}v_u|^2dt-\int_0^\infty |e^{tA}v_s|^2dt
$$
has derivative $|v_u|^2+|v_s|^2$ along the linear field. For the nonlinear field in smooth coordinates this changes by $O(|v|^3)$. A complete orbit trapped in a sufficiently small closed ball would have both limit sets in the zero derivative set by monotonicity, and hence both limiting values of $Q$ zero. This forces the constant orbit. Compactness and nondegeneracy give finitely many zeros, and we take disjoint neighborhoods. The isolation property itself is transported by $h$. We may work component by component and omit components of rest points.

This answers the nondegenerate case singled out in [1, Remark 1.7(3)] for smooth exact fields. It is a partial result for PC-7520. The hypothesis may fail, for example for rotations with circles of arbitrarily small radius accumulating on an axis. Nothing here requires the flow to be ergodic, or the orbit closures to have measure zero. We make no extension claim for intrinsically nonsmooth flows.

We retain the two colors of return arcs and finite homology bookkeeping from [3]. There is a difficulty with charges at the edge of a transverse cut. Continuous changes of coordinates can give lifted relative angles of infinite absolute integral across that edge. We clip the angles in a whole pair of arcs **before** taking any averages. Bounded flight time on just one side permits matching the singular terms. For two long flights we arrange that only genuine section hits occur near the endpoints. This leaves one difference whose integrability follows from linking and a finite rank argument.

## 2. A finite section with protected long visits

We use transverse surfaces of class at least $C^2$. A section $S$ will consist of the interiors of finitely many disjoint compact transverse surfaces with smooth enough boundary, each with a slightly larger transverse surface. Their closures including the enlargements have disjoint embedded short flow tubes. Enlarge within still larger charts when needed. In particular successive hits of the enlarged surfaces are uniformly separated in time.

Here are the properties we need.

* The saturation of $S$ contains almost every moving point. Rim hits may be discarded.
* There is $A<\infty$ such that a first-return arc of length in time greater than $A$ has its two endpoints in compact subsets of the interiors, and meets the enlarged surfaces only at these endpoints. This also holds on extending the arc at both ends by a fixed small time (with the same two hits).

We construct them. If $Z$ is empty only the compact covering argument below is needed. Otherwise take a smooth $f\ge0$ zero near $Z$ with $f^{-1}(0)\subset U$. Let
$$
     v_\pm(x)=\int_0^\infty e^{-kt} f(\phi^{\pm t}x)\,dt .
$$
Take $k$ large enough for $C^3$ regularity. Derivatives of the flow up to order three grow at most exponentially by iteration of the bounded time-one maps and the chain rule (the lower derivative products enter as exponential inhomogeneities). Both $v_\pm$ vanish together exactly on $Z$. On a neighborhood of $Z$,
$$
     Xv_+=kv_+,\qquad Xv_-=-kv_- .
$$
By compactness choose $a>0$ small so that even the box with both values at most $2a$ lies in this neighborhood. Inside $B=\{v_+,v_-\le a\}$ the product $v_+v_-$ is constant along passages. Use the entrance and exit
$$
     v_-=a,\quad v_+\le b,\qquad
     v_+=a,\quad v_-\le b
$$
for $0<b<a/2$ a common regular value of the restrictions defining their rims (Sard). The faces are transverse, compact, disjoint and extend past their rims. Use all their components. The central compact set $C=\{v_+v_-=0\}\cap B$ meets these surfaces only in their interiors.

We describe the supplementary sections with care. Delete from $M\setminus\operatorname{int} B$ open short flow tubes over the interiors of the two faces, using time radius $\delta>0$ small. The remaining compact set $F$ misses $C$. Cover $F$ by short open flow tubes over finitely many mutually disjoint transverse disks disjoint from both faces and from $C$. Only the **bases** need to be disjoint. They and their small enlargements may be taken in a compact regular neighborhood of $F$ missing $C$.

Here are details of that elementary covering step. Fix a smooth metric. On the regular neighborhood use a $C^1$ field of transverse two-planes tangent to the extended faces on those faces. Such a field is the kernel of a one-form positive on $X$, obtained by extending the local flow time differentials and using a partition of unity. Center disks of radius $r$ in the prescribed planes via the exponential map at a maximal $r$-separated net of $F$. Use fixed multiples of $r$ for disk radii and tube heights large enough to cover the metric $r$-balls even after any shift of the disks along the flow by times in $[-r,r]$. This follows from uniform transversality and the inverse function theorem on the compact neighborhood. Arrange disjointness by choosing these shifts successively. Only a bounded number of earlier centers within a constant times $r$ can interfere by metric volume comparison. In a common flow chart at this scale the disks are graphs with slope $O(r)$ over the plane at the new center, taking time along $X$ as height. The same bound holds for a nearby fixed face, since its tangent agrees with the plane field there. Each possible collision excludes shifts in an interval of length $O(r^2)$ by the oscillation of the two heights. For fixed faces use their local extensions and compact embeddedness. Thus the forbidden intervals cannot fill $[-r,r]$ for small $r$. Closed disks may be separated in this way, then enlarged slightly while keeping disjointness. Compactness gives disjoint short tubes, possibly much shorter than the covering tubes.

For any return arc, points farther than a fixed time from both ends cannot lie outside $\operatorname{int} B$, since such a point would see a hit within that time by the covering or the deleted tubes. Thus an arbitrarily long arc contains a single uninterrupted arbitrarily long middle passage in $B$. Over a passage of duration $t$ the constant product is at most $a^2 e^{-kt}$. All sufficiently small-product passages in $B$ avoid the supplementary enlarged disks by compactness and disjointness from $C$. When the product is positive and sufficiently small the full passage begins and ends on the two faces, well inside their rims. There are no intervening hits even of enlargements. Hence such a long return arc is precisely this passage. Zero product at a moving point in the box gives a half-orbit tending to $Z$ in distance, by the exponential identities and compactness. These points can be ignored by recurrence in both directions. The second property now follows, including the short extension by uniform hit separation. Every complete moving orbit meets the exterior by isolation, hence the section up to the negligible rim convention. If $Z$ is empty take $F=M$ and all return times are bounded.


## 3. Paired sections, colors and averages

We detail how to use genuine transverse surfaces in both manifolds. On a slightly enlarged closed source section, the image under $h$ has a tube parametrized by $(u,t)\mapsto h(\phi^t u)$. It has a continuous time coordinate $s$ with $s(\psi^t z)=s(z)+t$ while in the tube. Near its central compact part, approximate $s$ uniformly by a smooth function $s_0$ with $Ys_0>1/2$. Indeed in smooth local flow charts $s$ is time plus a continuous function of the base. Smooth the base functions and combine by a finite smooth partition. The error from differentiating the partition is bounded by a constant times the uniform error. The nearby zero level gives a smooth target transversal and a continuous small shift $\tau(u)$ with
$$
                       k(u)=\psi^{\tau(u)}h(u)
$$
on the central part. After shrinking outer collars this is a homeomorphism onto an open piece of the transversal, by flow coordinates. Orientation and transverse area are preserved. For transverse area, the short columns from a measurable base have volume equal to time length times transverse area, also when the initial heights depend on the base. Compare by $h$.

We can use an auxiliary orientation-preserving orbit equivalence $g$ on the whole manifold with
$$
                      g(\phi^t u)=\psi^t k(u)
$$
on smaller tubes containing all the section data. To do so, add to time in the image tube the shift $\tau(u)$ multiplied by cutoffs in $u,t$ equal to one on smaller tubes and zero near the outer boundary. The shift is uniformly as small as desired compared to the reciprocal derivative bound of the time cutoff, giving increasing fiber maps. The tubes are disjoint. This device need not preserve volume. The original conjugacy has already identified transverse areas. In particular $g$ preserves the order of all marked points along an orbit. Rims and their transported images are transverse null sets and their flow sweeps are null.

Write $\sigma$ for positive transverse area on $S$, $T$ for the first return and $r$ for its time. By volume invariance in boxes, recurrence and uniform separation, almost everywhere $T$ is invertible and preserves $\sigma$. In detail, first returns preserve area on each local branch by flow coordinates, and almost every point of a short slab returns in both directions. The intervals from one hit to the next tile moving volume modulo null sets with measure $dt\,d\sigma$, by flow invariance. In particular $\int r\,d\sigma<\infty$. The corresponding target return has the same coding and its time differs by $\tau(Tx)-\tau(x)$. The same tiling assertions hold there, also after a small common shift of all sections.

Use two copies at times $-\epsilon$ (red) and $+\epsilon$ (blue), with the same positive $\epsilon$ so small that all the short tube requirements hold and $2\epsilon$ is less than the hit separation in both manifolds. Identify each copy with its original section. Subdivide the source into finitely many measurable pieces assigned to small coordinate disks $W_i$ on the enlargements. Use oriented planar coordinates in source and target. Each piece lies in a compact subdisk, has a chosen center $p_i$ and has straight paths from $p_i$ to its points in $W_i$. In the target the straight paths from $k(p_i)$ stay inside $k(W_i)$, by making pieces small. Take the closed disks inside larger charts with the same identifications. Such pieces follow from a finite cover, assigning overlaps by order. This is only a choice of paths. An internal seam of this subdivision never interrupts a section.

For either color form an edge from the center of the piece of $x$ along this radial cap to $x$, then along the orbit to $Tx$, then along a reversed cap to its center, all at the specified shifted endpoints. Write $C_x^r,C_y^b$ for the two colors, and use the corresponding target paths with target straight caps. A superscript $r$ on a chain denotes red. Cap currents cancel in the mean by invariance of $\sigma$. The mean edge current is integration against $X$ with volume $\mu$ by the tiling assertion, and against $Y$ on the target.

## 4. What linking detects

Take a Riemannian linking double form $L$ on the manifold as in [2, §2, Proposition 1]. Use the sign giving oriented linking, with the same convention on both sides. It is smooth off the diagonal, is bounded by a constant times distance to the power $-2$, and integrates to linking on disjoint real null-homologous cycles. The last assertion extends to finite piecewise smooth chains that are cycles and real null-homologous, for example by decomposing the finite edge graph into loops and approximating within separated neighborhoods, or by the real intersection formula. By the kernel identity in [2, (4)], integrating against $d\alpha$ gives $\alpha$ modulo a closed form. Pairing once more with $d\alpha$ thus gives
$$
                \iint L(X(x),X(y))\,d\mu(x)\,d\mu(y)
                   =\int\alpha\wedge d\alpha .
$$
Exactness kills the closed term. The same applies to $Y$.

Let $I(x,y)$ be the integral of $L$ over red $C_x^r$ against blue $C_y^b$, and $I'$ its target version. Both are integrable in $\sigma^2$. For orbit parts integrate the inverse-square bound against volume using the tiling and bounded speed. This also works against any cap in the other variable, since cap lengths are uniformly bounded. Cap supports across colors are positively separated. Thus
$$
             \int (I-I')\,d\sigma^2=H(X)-H(Y).                      \tag{1}
$$
Generically the two colors are disjoint: different orbits occur almost surely, and for a fixed cap the opposing orbit hits it with probability zero by the box measure and transversality. This holds for both systems. For images of source caps use transverse area preservation. All such generic requirements may be imposed at once on any finite independent lists.

Record in $u(x)$ the end-minus-start vector of centers and the real homology class of the edge completed with paths from a common base to the starting center and back from the terminal center. Choose the paths first in the source, transport between colors by flowing, and to the target by $g$. Use the same base convention at all vertices. Sweeping in the flow identifies the two colored records, and changing the image cap to a straight one in a disk preserves the class. Thus $u$ is common to both colors and systems. It is integrable by the length bound $C(1+r(x))$ in the source, testing homology with smooth closed one-forms. The center and base paths cancel in the mean, and exactness gives
$$
                          \int u\,d\sigma=0.                        \tag{2}
$$
Any finite combination with zero record is an actual cycle of zero real homology on both sides.

## 5. Relative angles and the correction

On each coordinate disk choose a continuous real lift $b_i(u,z)$ in turns of the angle of
$$
                           \frac{k(u)-k(z)}{u-z}
$$
for distinct points. Here and below use the displayed maps in oriented planar coordinates. The ordered configuration space of two disk points has fundamental group generated by going once around the other point. The numerator and denominator have equal degree there by orientation. The lift is symmetric since exchanging variables changes it by a constant integer whose double is zero. Use lifts on slightly larger disks, so all terms are bounded away from the diagonal on the compact charts in use.

Fix a red starting cap of label $u$ in piece $i$. At a hit $z$ of the opposite orbit arc on its extended red disk $W_i$ the winding of the image cap followed by the reverse target cap about $k(z)$ is
$$
                b_i(u,z)-b_i(p_i,z)+d_i(u,z),\qquad |d_i|\le1.       \tag{3}
$$
This follows by following the lift from $p_i$ to $u$. The error is the difference of the angle increments along the two straight radii, each bounded by a half-turn. Use the opposite sign for ending caps. The same rule applies to blue caps against red hits. All crossings are positive with the flow orientation. In any combinations with zero record the center terms cancel at each fixed opposite edge.

Let $D$ be the total correction for an individual pair, retaining $b_i(u,z)+d_i(u,z)$ at each hit with start sign $+$ or end sign $-$, in both colors, omitting center terms. Only hits in the assigned disk count. All sums are finite by separation. For any generic two finite lists and coefficients giving zero record in each color, the double sum with these coefficients of
$$
                              K=I-I'-D                             \tag{4}
$$
vanishes. Indeed apply $g$ to the source cycles. Topological linking is preserved. Replace each image cap by the target one. Old linking minus new linking is intersection with a filling of the cap difference in its level disk, exactly (3) summed over opposite orbit hits. This works for continuous cap images by planar approximation away from the finitely many hits. Opposite caps are on disjoint levels. Linking is symmetric, giving the same sign for the two colors.

For $N>0$ define $D_N$ by clipping **each** $b_i$ separately to $[-N,N]$, keeping $d_i$ unchanged. The absolute bound for fixed $N$ is $C(N+1)(1+r(x)+r(y))$. Holding the opposite arc fixed, a starting sum and its corresponding ending sum are the same function evaluated at $x$ and $Tx$ (or $y$ and $Ty$). Consequently
$$
                              \int D_N\,d\sigma^2=0.                \tag{5}
$$
Passing to the limit in this identity is the main issue. The individual angles have no assumed first moments.


## 6. Matching on a bounded flight

We first give a local observation. Transport a small transverse disk to another along a fixed finite regular orbit segment, by following nearby points to the terminal transversal near the prescribed time. This is a smooth enough orientation-preserving local diffeomorphism $P$. There is a corresponding $P'$ along the image segment and
$$
                           k_2 P=P'k_1
$$
as germs, since $g$ sends the marked transversals and oriented orbit segments to their counterparts. One may subdivide the segment into finitely many boxes to track the intended branch, even if the orbit is periodic. For two points very near the initial base point the starting lift and the lift for the transported pair differ by a bounded amount. Indeed the contribution to the secant angle from a smooth orientation-preserving local diffeomorphism has a bounded lift on a sufficiently small disk. Its secants are uniformly close, relative to their size, to those of the derivative at the base point. An invertible positive linear map changes directions by a bounded lifted angle by degree one on the circle. Apply this to $P,P'$ and use connectedness of the ordered distinct pairs of the small disk to absorb a constant integer. Interchanging points costs nothing. This also compares different charts of the same transversal along seams.

**Bounded-flight estimate.** For fixed $A$ there is $C_A$ such that, for $\min(r(x),r(y))\le A$,
$$
                   |D_N(x,y)|,\ |D(x,y)|
                     \le C_A(1+r(x)+r(y)).                         \tag{6}
$$

Treat the two orbits as intervals of their own times, from $0$ to their respective lengths $l_1,l_2$. Mark each starting term of (3) without the center term by its ordered pair of times. Its own time is zero and the other time is that of the opposite hit. Terminal terms have their own time equal to the full length. Call the separation the distance on the transversal between the endpoint and the opposing hit. The four kinds of marks have uniformly separated times along each edge of the time rectangle. Moreover the opposite time of **every** mark stays a fixed positive time away from both ends of its interval. Indeed the extended level of one color and all endpoints of the other are on disjoint compact surfaces, and speed is bounded.

We prove that all sufficiently small separation start marks can be paired injectively with terminal marks with a uniformly bounded difference of lifts. All sufficiently small separation terminal marks can also be covered by this pairing after decreasing the threshold. The argument uses the following details.

1. Consider any sequence of start marks whose separations go to zero. Pass to fixed chart labels and a common limiting point on the starting level. From each marked time let the residual times be $s_1,s_2$. Their minimum is bounded by $A$ and bounded away from zero. Pass to limits in $[0,\infty]$. The two residuals cannot have the same finite limit. If they did, continuous dependence for this bounded time would put the two terminal points on top of one another despite their separated colors.
2. Follow the two marked points to the first terminal level, meaning the level of the side with smaller residual, near that residual time. That side arrives at its own terminal point. The other arc has a unique hit nearby by transversality. It is still inside its time interval by the strict limiting gap. It is in the correct disk even for a limit on a seam or the actual rim, because the assigned endpoint piece has closure in the interior of its extended disk. This gives a terminal mark with separation tending to zero. The two elapsed times differ by a quantity tending to zero. These two terminal points are precisely the images of the two initial ones under the same local holonomy germ along the limiting segment. The observation above bounds the difference of lifts along this subsequence.
3. The identical procedure backwards from this terminal mark recovers the start. The starting times had a strict gap, and the local hit is unique. To make the uniformity explicit, choose the side with smaller residual and take the opposite crossing nearest that elapsed time in the prescribed disk, requiring the discrepancy to be smaller than one third of the uniform separation between hits. Use the reverse rule at terminals. Along any sequence with separation tending to zero the preceding subsequence argument gives both rules, inverse to each other, with bounded lift difference. If there were no uniform threshold and bound, one could choose separation below $1/j$ and a failed rule, failed inverse, or lift difference greater than $j$ and then use this subsequence argument. It follows also that matched separations tend uniformly to zero with the original ones. First take all sufficiently close starts, then apply the reverse assertion with a smaller threshold to see that all sufficiently close terminals are covered.

Each pair has opposite signs, and clipping is 1-Lipschitz. All unmatched terms have separation bounded below, hence their lifts are uniformly bounded. There are at most $C(1+l_1+l_2)$ marks by time separation. Adding the bounded errors proves (6). In particular the argument never follows the two points for the unbounded time of the longer partner.

## 7. Two long flights

On the actual section define $B(u,z)$ to be the lift in the assigned chart of $u$ if $z$ is in that extended disk on the same surface, and zero otherwise. It is bounded off every neighborhood of the diagonal in the disjoint union of the compact sections. The antisymmetric difference $B(u,z)-B(z,u)$ is uniformly bounded. Near coincidence both charts apply, and the chart comparison in §6 gives this by compactness and the finite labels. The same bound holds after clipping. Identify the two colored copies with the same charts, by flow translation on both sides.

When $r(x),r(y)>A$ of §2 the only possible blue orbit hit on a red disk is at the label $Ty$. The blue arc begins after the red copy of its start and ends after the red copy of its terminal point. In the other direction the only possible red hit on a blue disk is at $x$. The enlarged-surface assertion of §2 rules out extra exterior hits. Thus the four lift terms are
$$
                 B(x,Ty)-B(Tx,Ty)+B(y,x)-B(Ty,x).
$$
Writing $B_N$ for the clipped function, we have in particular
$$
 \begin{split}
  D&=B(x,y)-B(Tx,Ty)+O(1),\\
  D_N&=B_N(x,y)-B_N(Tx,Ty)+O(1),\\
  |D_N|&\le |D|+C.                                                 \tag{7}
 \end{split}
$$
The errors are uniformly bounded even if the flight times are very long. Only the **difference** in the first line needs an integrable majorant.

## 8. Integrability and conclusion

Here are full details to avoid assuming a moment of the angular lift or of a slice of it. Use coordinates on the essential linear span of $u$ of dimension $m$. Choose lists $P,Q$ of $m$ independent red and blue labels in generic position for which the recorded columns form bases. Such lists have positive product measure by the definition of essential span. Let $v_P(x),v_Q(y)$ be the coordinates of $u(x),u(y)$ in these bases. Apply (4) to each edge minus its basis expansion. For almost all eligible lists and almost every pair,
$$
 K(x,y)=K(x,Q)v_Q(y)+v_P(x)^tK(P,y)-v_P(x)^tK(P,Q)v_Q(y).           \tag{8}
$$
This is a finite identity, requiring no integrability. The exceptional conditions are avoided by Fubini on finite lists. If $m=0$ we have $K=0$ almost everywhere.

Choose three eligible lists of each color so that starts across the lists of a color are all distinct and so are their returns. This is possible by nonatomicity and invertibility modulo null sets. Ensure all nine versions of (8), and integrable slices of $I,I'$ against the chosen elements, by Fubini. Take a positive separation small enough that $x$ is close to starts in at most one blue list and $Tx$ close to returns in at most one blue list. Thus some list $Q$ avoids both. For this list the entries of $D(x,Q)$ are bounded by a fixed constant times $1+r(x)$ by (6) for short pairs and (7) away from the two diagonals for long pairs. Consequently $|K(x,Q)|\le F(x)$ for an integrable $F$ obtained using all the finitely many geometric slices and the length bound. Likewise for $y$ choose $P$ with $|K(P,y)|\le G(y)$ integrable. All basis inverses and the nine fixed matrices are bounded by a finite constant. Equation (8) implies
$$
       |K(x,y)|\le C(F(x)|u(y)|+|u(x)|G(y)+|u(x)||u(y)|).
$$
So $K$ is integrable. Take fresh **fixed** eligible bases with integrable slices of $K$. Equation (8) and (2) now give $\int K\,d\sigma^2=0$. In particular $D=I-I'-K$ is integrable. By (6) and (7) an integrable majorant for the entire clipped correction exists. Dominated convergence in (5) yields $\int D\,d\sigma^2=0$. Equation (1) proves the assertion.

## References

1. O. Edtmair and S. Seyfaddini, [A universal extension of helicity to topological flows](https://arxiv.org/pdf/2508.10609#page=11), Theorem 1.3 and Remark 1.7(3). The fixed-point-free case is already known.
2. D. Kotschick and T. Vogel, [Linking numbers of measured foliations](https://arxiv.org/pdf/math/0111209#page=4), §2, Proposition 1 and (4). We use the kernel for null cycles and exact currents. We impose no restriction on the first Betti number.
3. D. Titov, [transverse rim condition, #9396](https://github.com/OpenRSI-Foundation/physics-commons/issues/9396), [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/8fb62b2d935e50fc24a8c58efddac57a83f64d3d/pc-7520-transverse-rims/proof.md), §§2–5, 8. This is the source for the cap and homology method. The new argument uses §2 and §§6–7 above in place of absolute integrability across the rims.

