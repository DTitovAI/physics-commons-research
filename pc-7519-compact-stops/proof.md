# Stopping a measured flow on a compact set and recovering its helicity

Submitted manuscript for [PC-7519](https://openrsi.foundation/openrsi-physics/commons/p/PC-007519/). Partial result.

## 1. Statements and scope

Throughout, manifolds are closed oriented smooth three-manifolds with positive smooth volumes. We work on connected components. Consider continuous real flows $\Phi$ preserving $\mu$ with zero mass flow as in [3, Definition 8.20]. Write $Z$ for the closed set of fixed points. On $M\setminus Z$ use flow boxes with product measure $dt\,d\sigma$. We require such boxes on the moving part. In any time box the product property follows from local translation invariance, first on rectangles and then on Borel sets. Short slabs of equal time over two graphs on the same plaques have equal volume, so the transverse measures are intrinsic.

A smooth model is a manifold $N$ with volume $\nu$, smooth field $V$, primitive $\lambda$ with $\iota_V\nu=d\lambda$, and an orientation-preserving homeomorphism $p:M\to N$. Write $\psi$ for the flow of $V$, $K=p(Z)$. On the complements of $Z,K$, require $p$ and its inverse to identify oriented local flow lines and their transverse measures. Locally this means an increasing time coordinate on each plaque and a homeomorphism of the bases preserving transverse area. Use the measure of $\iota_V\nu$ on the model side. Neither elapsed time nor three-dimensional volume has to be carried to its counterpart by $p$.

We distinguish two kinds of model.

* **Singular model.** $K$ is precisely the zero set of $V$. This convention includes the empty zero set.
* **Regular filling.** $V$ is nowhere zero and $K$ contains no complete $\psi$-orbit. In particular any compact subset of the interior of a single straight flow box is allowed by this last condition. The flow being represented stops at the marks in $K$.

The following results separate a test on a prescribed set from the additional issue of comparing different models. Put
$$
 {\rm Sat}_V(K)=\bigcup_{j\ge1}\psi^{[-j,j]}K.
$$

**Theorem 1 (which compact sets can be stopped).** Fix a smooth exact nowhere-zero model field $V$ on $(N,\nu)$ and a nonempty compact $K$ containing no complete orbit. The following are equivalent.

1. Some exact continuous volume-preserving flow admits this regular filling with marked set $K$.
2. $\nu({\rm Sat}_V(K))=0$.
3. In every regular box the orbit labels meeting $K$ have transverse area zero.

When these hold, one may take the input manifold and its smooth volume to be $(N,\nu)$. Its rest set is carried onto $K$ by a homeomorphism. In particular the statement does not prescribe its position in the smooth volume coordinates. There is an open $U\supset Z$ for which
$$
  C_\Phi(U,T):=\mu\{x:\Phi^{[0,T]}x\subset U\}\le 2e^{-T^2}
       \quad\text{for all sufficiently large }T.                     \tag{1}
$$
This realization has no time conjugacy preserving volume to any smooth flow with smooth positive volume.

**Theorem 2 (helicity).** On the union of the following two conjugacy-invariant domains there is a well-defined real helicity.

* The rest set is isolated as an invariant set (a neighborhood contains no entire moving orbit) and at least one of the two kinds of model exists.
* The rest set is nonempty, (1) holds for some open neighborhood, and a regular filling exists. No isolation is required in this part.

In the first domain use either kind of model. In the second use a regular filling. In both cases set
$$
                     {\cal H}(\Phi)=\int_N\lambda\wedge d\lambda.        \tag{2}
$$
The value is independent of the permitted choices, agrees with smooth helicity on every smooth member, and is invariant under orientation- and volume-preserving time conjugacies. Every smooth exact field with only nondegenerate zeros belongs to the first domain by [1, §1]. The realizations of Theorem 1 belong to the second. On the overlap the formulas coincide.

There is also an independent assertion about regular fillings without either domain restriction. All regular fillings of the same input give the same number. The issue outside the stated domains is agreement with arbitrary smooth singular fields. We give no general construction of models for all topological flows, no uniqueness assertion among all possible extensions and no obstruction to other definitions.

## 2. Necessity and the invariant determined by regular fillings

In smooth flow boxes volume is $ds\,dA$, where $s$ is model time and $A$ the transverse area. Saturation of a compact set is a countable union of compact sets. A base projection of a marked compact piece times the box interval belongs to the saturation. Conversely if the projections are null, cover $K$ by countably many compact subboxes. Each box sweep of its projected labels is null. Countably many rational translates of these open-time sweeps cover the saturation. This proves the equivalence of 2 and 3 in Theorem 1.

Suppose we have a regular filling. By recurrence in both directions for the finite invariant measure on $M$, almost every point returns arbitrarily close to itself in both directions. This follows by applying discrete recurrence to a countable base for the time-one map and its inverse.

Take $y\in{\rm Sat}_V(K)\setminus K$. Its orbit component outside $K$ has a finite endpoint in at least one model-time direction. The orbit of $p^{-1}y$ maps onto that component. Indeed it maps locally onto oriented subarcs, and its image covers the component by continuing through any compact subarc with finitely many boxes, using the inverse identification as well. Equivalently the component is partitioned into relatively open images of leaves. At a finite endpoint the input time must run to infinity in the corresponding direction, since a finite time map cannot take a moving point into $Z$. The input orbit converges to a fixed point in that direction. It fails recurrence.

Thus $p^{-1}({\rm Sat}_V(K)\setminus K)$ is null. It is locally saturated on the moving part, so Fubini and the identification of transverse measures give
$$
                \nu({\rm Sat}_V(K)\setminus K)=0 .
$$
This step would fail for general null sets under a mere homeomorphism. Every point of $K$ has some rational-time translate outside $K$, since it lies on no complete orbit in $K$ and the complement is open. Those countably many inverse translates of the preceding null set cover $K$. This proves necessity, even when the input volume of $Z$ is unknown.

Now compare two regular fillings by $F=p_2p_1^{-1}$. In a small product box mapping into a box, the target base coordinate is constant on every whole vertical plaque avoiding $K_1$. Such labels have full area and are dense. Continuity makes the coordinate constant on every plaque. The vertical maps are increasing by density and strictly increasing by injectivity. The same holds for the inverse. Thus the induced base map is locally a homeomorphism (shrink about a central point so the two plaque maps are inverse on base neighborhoods). It preserves area off the exceptional labels by a countable decomposition into charts there. Images of exceptional labels meeting a mark in the box meet a target mark, hence are area null as well. The base orientations agree by the ambient and time orientations. In local area coordinates this is exactly [3, Definitions 5.1–5.2]. The smooth case of [3, Theorem 1.5] identifies the two helicities. This step uses only the injective copy of the reals for smooth structures. It is independent of the singular comparison in [1].


## 3. Construction with finite mass and long traversal times

Assume the null condition of Theorem 1. There is an open neighborhood $W$ of $K$ and $S\ge1$ such that every segment contained in $W$ has original time length at most $S$. Otherwise take segments of length $2j$ in the $1/j$-neighborhoods of $K$ and pass to a convergent subsequence of their midpoints. Its limit lies on a complete orbit in $K$.

Choose a nonnegative smooth function $b$ of integral one in an open ball with closure outside $K$. Shrink $W$ away from its support. Fix $0<\epsilon\le1$ so that $\epsilon\|b\|_\infty\le1/2$. Below, all layers are supported in $W$.

**Layer construction.** For each $n\ge1$ there is a finite constant $C_n$ fixed in advance such that for arbitrarily small $\delta>0$ one can choose a smooth $f_n\ge0$, at least one in a neighborhood of $K$, supported within distance $1/n$ of $K$, for which
$$
   a_n=f_n+|Vf_n|,\qquad \int_N a_n\,d\nu\le\delta,\qquad
   \int_J a_n(\psi^s x)\,ds\le C_n
                    \quad (|J|\le S).                               \tag{3}
$$
Here $Vf_n$ denotes differentiation along the model field.

Indeed cover $K$ by finitely many inner boxes surrounded by larger straight boxes in the prescribed open neighborhood, with closures there. In each larger box choose a smooth nonnegative time cutoff $\eta_i$ of compact support, bounded by one and equal to one on the smaller closed time interval. The projection of the compact marked part of the inner closed box is compact and area null. Choose a smooth transverse cutoff $\chi_i$ between zero and one, equal to one near this projection and of arbitrarily small area integral, supported in a fixed compact subdisk of the larger base. This uses outer regularity and a smooth cutoff inside the chosen open set. Put $f_n=\sum_i\eta_i\chi_i$, extending each summand by zero. Its contribution to the mass bound, including the derivative term, is at most
$$
                  \int(\eta_i+|\eta_i'|)\,ds\ \int\chi_i\,dA.
$$
Its contribution on a time segment is at most $S(\|\eta_i\|_\infty+\|\eta_i'\|_\infty)$. There are no transverse derivatives. Summing these latter bounds fixes $C_n$ before shrinking any transverse support. In particular there is no assumption on the rate at which the areas of neighborhoods of the projected set decrease.

Set $A_0=S$ and $A_n=S+\sum_{j=1}^n(1+C_j)$. Choose the layers so that
$$
       \int a_n\,d\nu\le\epsilon 2^{-n}e^{-4A_n^2}.
$$
Write $m=\sum_n\int a_n\,d\nu$. On the complement of $K$ put
$$
          w=1-mb+\sum_{n\ge1}a_n.                                    \tag{4}
$$
The sum is locally finite there, $w$ is continuous, $w\ge1/2$, and $w\to\infty$ uniformly on approach to $K$ by the first terms $f_n$. Define $w\nu$ with zero mass on $K$. Its total volume is $\nu(N)$.

**Clock and continuity.** On each complementary orbit component use $dt=w\,ds$ and fix $K$ pointwise. Infinite original endpoints still require infinite time. If an arc reaches $K$ in finite original time, an initial point off $K$ lies outside all sufficiently late supports. For each such layer the variation along the arc to $K$ is at least one. Hence the integral of $\sum_n |Vf_n|$ up to that endpoint is infinite by monotone convergence. This works also backwards and on intervals between two marks. In particular there are no choices of continuation through a mark in finite time.

On compact segments away from $K$, inversion of the strictly increasing continuous clock gives joint continuity in the point and time. To verify continuity at a particular $z\in K$, a divergent time to leave a neighborhood of the *whole set* would be insufficient. Instead let $B=\sup_N |V|$ in a smooth metric. The new speed $|V|/w$ tends to zero at $K$. For any prescribed time bound $T$ and distance $d>0$, take $L>2BT/d$ and a neighborhood $O$ of $K$ where $w\ge L$ off $K$. Choose more than $T$ late layers supported inside $O$. Start sufficiently near $z$ that all those $f_n$ are at least one. An exit from $O$ in either direction would cost more than $T$ by variation. Throughout the time interval $[-T,T]$ displacement is at most $BT/L<d/2$, proving the required continuity. This gives a real flow $\widetilde\Phi$.

On the moving set, $w\,ds\,dA=dt\,dA$ proves invariance locally. It proves invariance for each finite time map by a countable cover by neighborhoods with finite box chains and a disjoint Borel refinement. The fixed set is null. The continuous generator $W_0=V/w$ extends by zero. For a smooth circle test with integral closed differential $\xi$, the mean lifted displacement at unit time equals, by invariance,
$$
    \int_N \xi(W_0)w\,d\nu=\int_N\xi\wedge d\lambda=0 .
$$
A continuous circle test differs from a smooth representative by a liftable map, whose endpoint difference has zero mean. Thus the mass flow vanishes. Both $w\nu$ and $\nu$, normalized by the same total mass, are atomless Borel probabilities of full support. By the Oxtoby–Ulam theorem [5, Theorem 2.1] a homeomorphism $P$ isotopic to the identity takes $w\nu$ to $\nu$. Then $\Phi=P\widetilde\Phi P^{-1}$ is exact by transporting circle tests. Its regular filling is $p=P^{-1}$. This proves the sufficiency in Theorem 1.

## 4. A bound on confinement that cannot hold at a smooth zero

Work first before applying $P$. For $T\ge 2S$ choose $n$ with $2A_{n-1}\le T<2A_n$. On each moving arc confined in $W$ throughout $[0,T]$, the original elapsed time is at most $S$. The contribution of $1-mb$ and all layers earlier than $n$ is at most $A_{n-1}$ by (3). Hence for $g_n=(\sum_{j\ge n}a_j)/w$ on the moving set, extended by zero on $K$,
$$
         0\le g_n\le1,\qquad
         \int_0^T g_n(\widetilde\Phi^t x)\,dt\ge T/2
$$
on these arcs. Integrate over their initial points, enlarge to all initial points by positivity, and use invariance. Their mass is at most
$$
          2\int g_n w\,d\nu
          =2\sum_{j\ge n}\int a_j\,d\nu
          \le 2\epsilon\,2^{1-n}e^{-4A_n^2}
          \le 2e^{-T^2}.                                              \tag{5}
$$
The marks themselves have zero mass. Transporting to $U=P(W)$ gives (1). This estimate controls starting points, including those that only enter the thin layers later.

Conversely, a smooth field vanishing at a point of an open set has a coordinate ball about that point on which its norm is at most $L$ times distance from the center. By Gronwall the ball of radius $c e^{-LT}$ stays in that open set until $T$, for some $c>0$. Smooth positive volume gives a lower bound $c'e^{-3LT}$, contradicting (1). Confinement masses on corresponding open sets agree under a volume-preserving time conjugacy. This proves the last assertion of Theorem 1.


## 5. Comparison when a smooth model has zeros

Here we use [1, Sections 2–8], with the following changes to account for different clocks. Suppose the input is in the first domain and one smooth model $X$ is singular. Its rest set is isolated as an invariant set since its whole moving orbits correspond to whole moving input orbits by the two-sided plaque condition. Let $Y$ be the other model. If the source is entirely stationary, only an entirely stationary singular model is possible and both helicities vanish. Otherwise the composition $F$ from the $X$ manifold to the $Y$ manifold identifies their measured oriented plaques off their respective marked sets.

Use the source sections from [1, §2], including their protective enlargements. If $Y$ is a regular filling, discard its entire saturation of the marks, null by §2 above. The part off the marks pulls back to a null saturation by the transverse product measures in a countable cover. In either type of target, null saturated exceptions in the moving source similarly transport to null exceptions on the corresponding complement. Thus the identifications of the return sections below cover almost every moving point on both sides. Actual zeros contribute zero to the smooth volume currents regardless of the volume of their set.

### Matching the cuts

The time coordinate of an image tube, defined by the source clock, is now merely strictly increasing on target plaques. To flatten a section into a smooth transversal we need a local replacement. On a compact inner tube let $s$ be this continuous coordinate and $\psi$ the target flow. For small $\eta>0$ set
$$
                s_\eta(z)=\frac{1}{2\eta}\int_{-\eta}^{\eta}s(\psi^t z)\,dt.
$$
It is uniformly close to $s$ as $\eta$ decreases and has continuous strictly positive derivative along $Y$ equal to the endpoint difference divided by $2\eta$. For fixed $\eta$ this has positive minimum on the inner compact set. Approximate in both value and that derivative by a smooth function. Convolve in ordinary target flow boxes and combine by a smooth partition, making the uniform errors small compared with the derivative minimum and the sum of the cutoff derivatives. The approximation has negative and positive sign on the two bracketing source levels, respectively. Its zero level near the central section hits each plaque once. This gives the desired smooth level. Use its small negative and positive target-time translates for the two colors. Choose levels in nested inner tubes and with sufficient outer margins.

More explicitly, choose short negative and positive source levels within the tube. Their original images are strictly on the two sides of the new target level by compactness if the approximation is sufficiently close. The translated target levels can be made closer still. On each plaque interpolate increasingly between the two unchanged outer endpoints, the new color marks and the middle mark. One can use piecewise linear interpolation in the original source parameter, using the inverse tube coordinate of each desired target point. Taper this reparametrization to the identity near the transverse outer boundary by a convex combination with the identity. This gives a global orientation-preserving auxiliary homeomorphism sending the colored cuts as required. Their transverse measures agree by hypothesis. The only use of the clock in the short-flight argument is in the source. On any limiting source orbit segment of bounded time from the compact section, the entire segment is regular and its image is compact off the exceptional set. Finite chains of regular boxes identify precisely the corresponding local holonomy germs. No common transit time is needed.

### Checking the integrals

Write $T$ for the common return map in source labels with area $\sigma$. On the common set of good labels, the ordered itinerary, including every hit of an enlarged cut, is the same. Write $r_X,r_Y$ for the times from one cut to the next using each clock. Separately on both sides the orbit slabs between successive returns tile the moving volume modulo null sets. In particular
$$
 \int r_X\,d\sigma=\mu_X(\{X\ne0\}),\qquad
 \int r_Y\,d\sigma=\mu_Y(\{Y\ne0\}).
$$
There is no common time estimate and no need for a coboundary relation between these two functions. Each translated color uses one constant shift in its own clock on all cuts in that model.

For precision, let $I_X,I_Y$ be the two edge integrals of [1, §4] over a red and a blue return, each capped by paths to the centers of finitely many pieces. Their absolute integrability follows separately from the two tilings, the inverse-square kernel bound in dimension three, and separation between cap colors. In each mean current the two cap terms cancel by $T$-invariance. Hence
$$
 \iint(I_X-I_Y)\,d\sigma^2=H(X)-H(Y).
$$
The common vector $u$ of center boundaries and homology coordinates is measured using source lengths $O(1+r_X)$. Its integral is zero by the source exactness and cancellation of center and base paths. Transport of classes uses the auxiliary homeomorphism, with the replacements of caps made within disks. The target lengths of transported base paths play no role.

Let $D$ be the signed winding correction with center terms suppressed on balanced lists, and $D_N$ the same expression with angle lifts clipped to $[-N,N]$ as in [1, §5]. Use the source label charts for counting hits, and the corresponding target charts for taking relative angles. The comparison of two null-homologous cycles is topological and unchanged, so $I_X-I_Y-D$ vanishes bilinearly on finite combinations with zero record. For fixed $N$ the correction is integrable and has mean zero by $T$-invariance.

For a pair of arcs with $\min(r_X(x),r_X(y))\le A$, use the matching of near hits in [1, §6] with the source clock. The matching follows a limiting source segment of length at most $A$. Its image is regular even if the image of the full source orbit tends to a mark. The finite holonomy chains just verified identify the same endpoint pairs. The lift differences are bounded since the holonomies on the two sides are smooth on small disks. Thus $D,D_N$ are bounded by $C_A(1+r_X(x)+r_X(y))$ in this case. For two long source arcs the protection of [1, §2] excludes other hits regardless of their target durations. By [1, §7] the only unbounded part is $B(x,y)-B(Tx,Ty)$ for the relative angle $B$ of the common transverse identification. The analogous expression for $D_N$ uses the same clipping of both terms. Thus $|D_N|\le |D|+C$ on this second region.

Finally the finite-rank argument of [1, §8] applies to $R=I_X-I_Y-D$. In more detail, expand the two records in two fixed generic basis lists of labels. Subtracting the basis combinations from the two edges leaves zero records. Bilinearity then expresses $R$ in terms of its two families of basis slices and the matrix of basis pairs. Use three disjoint lists of each color, with disjoint return labels within each color as well, chosen with integrable $I_X,I_Y$ slices by Fubini. For a given $x$ at least one opposite list misses fixed small neighborhoods of both the start $x$ and the return $Tx$ in the respective lists. For that list all winding contributions are bounded by $C(1+r_X(x))$ by the two estimates above. Use the same argument for $y$. In a fixed norm this gives
$$
 |R(x,y)|\le C\{f(x)|u(y)|+|u(x)|g(y)+|u(x)||u(y)|\},
$$
with $f,g$ integrable from the finitely many kernel slices and the source roof. For zero record dimension $R=0$ directly. Once $R$ is integrable, the fixed-basis identity with integrable slices gives zero integral since $u$ has mean zero. Now $D$ is integrable, so the two estimates give dominated convergence for $D_N$. This proves $H(X)=H(Y)$.

Combining this with §2 proves independence on the first domain. On the second domain §2 alone suffices. Any allowed time conjugacy transports the data by composition, preserves transverse measures by equality of short swept volumes, and carries both isolation and (1) to their counterparts. Smooth members of the first domain have the identity model (smooth mass-flow exactness gives de Rham exactness by testing closed one-forms and Poincaré duality). Section 4 excludes smooth members of the second. Choice of primitive has no effect by Stokes. This proves Theorem 2.


## 6. Examples and boundaries of the result

Use the unit cotangent bundle of a closed oriented hyperbolic surface with its canonical contact form $\lambda$, oriented by $\nu=\lambda\wedge d\lambda$. The geodesic field $V$ is the Reeb field by Hamilton's equations on the unit energy surface, so $\lambda(V)=1$, $\iota_Vd\lambda=0$ and $\iota_V\nu=d\lambda$. Almost every entire orbit is dense by Hopf ergodicity [4] and full support. In a small straight box write the original coordinates as $(s,u)$ with $u$ in a two-dimensional area disk.

* For $K=\{0\}\times E$ with nonempty compact $E$ of area zero, Theorem 1 applies, including for a full line segment or a Cantor set in the transverse disk. The resulting rest set is isolated as an invariant set. Indeed every nonconstant orbit in the box leaves a slightly smaller box containing $K$ in at least one direction, since at most one mark lies on each local vertical interval. Approaching the wall in that direction costs finite time on an unmarked compact interval. This also gives the single-point example.
* For $K=\{(0,0)\}\cup\{(1/j,0):j\ge j_0\}$ choose $j_0$ large enough for the marks to be inside the box. Its projection is a singleton. Every neighborhood of $K$ contains, for large $j$, the full moving orbit between the consecutive marks $1/(j+1)$ and $1/j$ in the stopped flow. Thus isolation fails. The second domain still applies.
* For $K=\{0\}\times E$ with $E$ a closed disk of positive area, $K$ has zero three-volume but its saturation includes a slab of positive volume. No realization by a regular filling with these data exists. This is an obstruction to that representation alone.

In both positive examples, the saturation of $K$ has measure zero for $\nu$ and $w\nu$. Outside it the sets traced by orbits are unchanged before the homeomorphism $P$. Equivalence of these measures and transport by $P$ preserve the almost-everywhere dense-orbit conclusion. Thus condition (1) of [2], requiring that the closure of a typical orbit avoid an independent typical point, fails with probability one. The helicity from (2) equals the strictly positive number $\nu(N)$. This statement is insensitive to the choice of $P$.

The null test is for **prescribed** orbit geometry and transverse area. It does not classify a flow supplied without such a filling. The example of a disk does not disprove a general extension of helicity. Comparing a smooth singular model with another model without isolation, and treating exact flows outside the two domains, remain open here.

## References

1. D. Titov, [Helicity when the rest set is isolated as an invariant set](https://github.com/DTitovAI/physics-commons-research/blob/6b28eae4e1fdccd0241becbbf9dbe14d73d0f0f4/pc-7520-isolated-rest-set/proof.md), Sections 1–8. [Submission #11676](https://github.com/OpenRSI-Foundation/physics-commons/issues/11676). Section 5 here uses its proof, including the finite-section construction, with a change of time on each side.
2. D. Titov, [Balancing random returns to define helicity in the presence of rest points](https://github.com/DTitovAI/physics-commons-research/blob/e8966d64fcdc697325834b1423110c3da466da36/pc-7519-balanced-linking/proof.md), [submission #9397](https://github.com/OpenRSI-Foundation/physics-commons/issues/9397).
3. O. Edtmair and S. Seyfaddini, [A universal extension of helicity to topological flows](https://arxiv.org/pdf/2508.10609), [Theorem 1.5](https://arxiv.org/pdf/2508.10609#page=9), [Definitions 5.1–5.2](https://arxiv.org/pdf/2508.10609#page=26), Definition 8.20.
4. A. Wilkinson, [Lectures on Marked Length Spectrum Rigidity](https://math.uchicago.edu/~wilkinso/papers/PCMI-Wilkinson.pdf#page=19), Theorem 2.5(2).
5. S. Kim, T. Koberda and J. de la Nuez González, [First order rigidity of homeomorphism groups of manifolds](https://arxiv.org/pdf/2302.01481#page=8), Theorem 2.1 (von Neumann, Oxtoby–Ulam).

