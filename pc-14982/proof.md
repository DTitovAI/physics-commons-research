# Continuum many unlabelled bifurcation diagram germs in three parameters

Denis Titov · PC-14982

## 1. Claim and strategy

**Partial result for [PC-14982](https://openrsi.foundation/openrsi-physics/commons/p/PC-014982/).** The present question asks for continuum many types within **every residual subset** of a common open set. That quantifier remains open here. The following theorem concerns occurrence. In an open set of jointly $C^3$ three-parameter families on $S^2$, with a distinguished transverse three-connection parameter, continuum many ambient homeomorphism types of the diagram germ occur. The examples used to attain this cardinality can be taken smooth.

This is the occurrence assertion of [Ilyashenko, Kudryashov and Schurov (IKS), §5.5, Conjecture 4](https://arxiv.org/pdf/1506.06797#page=37). We use their tears-of-the-heart configuration and the idea of counting the two sequences of connections on the line where the heart is kept. Their orbit-equivalence invariant does not by itself distinguish *sets of parameters*. The point here is to recover two kinds of marks from local complementary components and five-page intersections in the bare diagram. The central line need not be globally distinguished. A countability argument suffices.

The two-parameter heart diagram used in §4.1 is known. See [Andrey Dukov, thesis summary, Theorem 1 and Figure 2(a)](https://www.hse.ru/data/2022/12/05/1723173593/Summary.pdf#page=5) for the mixed saddle case. We derive that slice in our coordinates in order to locate the extra half-sheets in three parameters. IKS mention a strategy after their conjecture. No priority over an unpublished argument is claimed.

We construct models inside an open transverse class. We prove the cardinality for the set of germs occurring there. We make no assertion of pairwise inequivalence for all families of that open set, of a residual classification, or of a complete list of invariants.

## 2. A smooth model with exact passages

Fix $0<\lambda<1$ and $\mu>1/\lambda^2$. The saddles $L,M$ have characteristic numbers $\lambda,\mu$ (absolute stable eigenvalue divided by unstable eigenvalue). There is a loop of $L$ called the tear, and two connections $L\to M\to L$ called the heart. The two unused branches at $M$ are **inside** the heart. The free branches at $L$ forming the tear are outside the heart. This is the embedding of [IKS, §§2.1.2–2.1.4](https://arxiv.org/pdf/1506.06797#page=5). The two-saddle heart alone has no one-sided return at the central parameter.

Here are signed incoming section coordinates. Use $t$ at $L$ from the tear, $x$ at $L$ from $M$, and $y$ at $M$ from $L$. Zero means arrival along a stable branch. Use controls $a,B,\delta$ for the three translations. In small section intervals the passages are exactly

| Incoming | Next section or exit |
|---|---|
| $x>0$ | $y=-B+x^\lambda$ |
| $x<0$ | $t=-\delta+(-x)^\lambda$ |
| $t>0$ | $y=-B-t^\lambda$ |
| $t<0$ | $t_{\rm next}=-\delta-(-t)^\lambda$ |
| $y<0$ | $x=a-(-y)^\mu$ |
| $y>0$ | exit to the heart sink |

The unstable branches of $L$ start at $y=-B$ and $t=-\delta$. Those of $M$ start at $x=a$ and toward the heart sink. The remaining stable branch of $M$ comes from a source.

We specify how to realize the table and close up the flow, since arbitrary unwanted connections could change the germ.

* Use linear saddle squares $\dot u=u,\ \dot v=-\sigma v$, with $\sigma=\lambda,\mu$. Passage from $|v|=1$ to $|u|=1$ has exit magnitude $|u_{\rm in}|^\sigma$. Join the indicated sides by flow strips with identity transverse transport in oriented coordinates. At $L$ the two incoming sides feed opposite sides of each outgoing branch. At $M$ the exterior sector leads back to the exterior side of $x$. This gives precisely the signs in the table. The strips thicken the planar graph with three complementary disks. In a strip one realizes a translation on a smaller interval by a transverse velocity equal to the translation times a smooth longitudinal bump of integral one, tapered away from the interval. Choose the smaller intervals first, then the parameters small. All three gaps are independent.
* On the heart side, at zero parameters a small incoming interval on the free stable side of $M$ has two halves. One passes directly to the free unstable side. The other goes via $x>0$, $y>0$ and then to that same free side. Their outer endpoints can be taken on two regular trajectories from the incoming interval to the outgoing interval. Complete the two intervals to transverse circles by joining the remaining arcs with a flow rectangle between these two trajectories. Cap by a source and a sink. Equivalently the part left between the two trajectories is an ordinary strip with prescribed incoming and outgoing transverse arcs. This uses that the free rays of $M$ both lie inside the heart.
* On the tear side and the exterior side the zero-parameter returns on positive distances from the graph are $s^\lambda$ and $s^\rho$ respectively, with $\rho=\lambda^2\mu>1$. Each collar has a smooth transverse circle. In a cut-open return strip take a graph over one turn joining starting distance $s$ to distance $s^{1/\sigma}$ just before identification by the power return of exponent $\sigma$. It is strictly monotone in the transported transverse coordinate. Choose matching transverse germs at the ends by the return diffeomorphism away from zero and interpolate monotonically. Flow times on this compact strip are finite. The circles are crossed toward the tear cap and away from the exterior cap. Cap with a sink and a source respectively.
* In the tear cap insert a saddle $I$ and a source so that one stable branch of $I$ comes through the cap boundary. For instance in a straight flow box replace $(1,0)$ near the middle by $(u^2-d^2,v)$, using a scalar cutoff between zero and one equal to one near the segment $[-2d,2d]\times\{0\}$. The horizontal component on $v=0$ is positive in the taper, and off that axis $|v|$ is nondecreasing with strictly positive derivative where the cutoff is positive. This produces the specified pair, with no new return from the cap. Use the time reverse in the exterior cap for a saddle $E$ with one outgoing branch reaching the collar. The other branches go to or come from nodes. The insertions can be slid along the transverse circles.
* Use flow coordinates at regular seams, matching the time parameter by positive rescaling where needed. All modifications of passage maps are supported in interiors of regular strips. The cap boundaries stay transverse. The construction is smooth on the sphere. In particular no digitized sampling of a return map or gluing across a singular point is involved.

For precision about the endpoints of the itineraries, put the two transverse circles at distances $S,T$ on the positive and negative halves of the $t$ section, respectively, in the unperturbed model. On the exterior the first hit after crossing the boundary can be chosen anywhere in $(S^\rho,S)$. On the interior the last magnitude before crossing the boundary can be chosen anywhere in $(T^{1/\lambda},T)$. Indeed in a single turn the boundary graph traverses the entire interval between its two endpoint values in the transported coordinate. Choose $e_0,i_0$ strictly inside these respective intervals by sliding the two marked branches. The inequalities mean that the preceding exterior hit and following interior hit, if formally continued, would be outside the collars.

Put the translation $-\delta$ in a thin regular strip just upstream of the section, covering both chosen hits with positive margins and tapering to zero before the cap boundaries. The first exterior passage crosses this strip. The interior trajectory from the last hit reaches its cap before the next translation. This gives the first hit $e_0-\delta$ and the last target $-i_0$ on the intact heart line. All exterior iterates needed before entry and all interior iterates needed up to the target use the exact table. In particular all interior starting magnitudes at most $i_0$ for a step ending at the target or earlier are at most $i_0^{1/\lambda}$, strictly below $T^{1/\lambda}$. After a missed target the flow still exits on the inside. In the tapered region bounded away from zero this follows by compactness from the strict increase at zero parameters and transversality of the cap boundary. For arbitrarily small magnitudes it follows for $\delta>0$ from the table. A hit of the target from a later turn must have a preimage on the preceding turn, and these preimages are all in the exact range. Thus tapering adds no target hits.

## 3. The line and its events

Work on the punctured ray $a=B=0,\ \delta>0$ approaching zero. The first return in $t$ for $t>0$ is $t^\rho-\delta$. A negative hit with magnitude $s$ gives the next magnitude $s^\lambda+\delta$. The positive return strictly decreases while it survives. The negative magnitude strictly increases. For fixed $\delta>0$ both passages take finitely many turns. A zero at the incoming section terminates at $L$.

There are three possible extra connections along this ray.

1. **Exterior.** Start at $e_0-\delta$ and land at $0$ after $n$ positive-side returns. This gives $E\to L$.
2. **Interior.** Start at magnitude $\delta$ from $L$ and reach $i_0$ after $m$ inner returns. This gives $L\to I$.
3. **Through.** The exterior branch skips zero and enters with inner magnitude in $(0,\delta)$, subsequently hitting $i_0$. This gives $E\to I$.

All are simple as functions of $\delta$ with the indicated finite itinerary. Exterior hits have strictly negative derivative by induction. Inner magnitudes have strictly positive derivative, including after the skip. For each sufficiently large $n,m$ the first two conditions have one root each. For the exterior, successive roots decrease, since at the preceding root the next return would be $-\delta$, whereas at parameter zero the next hit is positive. For the interior use the inverse map $s\mapsto(s-\delta)^{1/\lambda}$ from $i_0$ until the test $s=\delta$, or use the strictly increasing forward recursion up to the target. At $\delta=0$ the forward value from zero is zero, and at the previous root one further step exceeds the target. The roots tend to zero since at any fixed positive parameter the passages take boundedly many turns. There are only finitely many events on compact subintervals away from zero, by the same bounds and monotonicity for each itinerary.

Choose $i_0$ avoiding the countably many coincidences between the first two lists, keeping $e_0$ fixed. Through events cannot coincide with an exterior event. At an interior event, the initial skipped magnitude $s$ would satisfy $0<s<\delta<s^\lambda+\delta$. Strict order under the inner map places its orbit strictly between consecutive hits of the boundary orbit from zero. This rules out a coincidence with the target.

For the exterior roots $\delta_n^E$ and interior roots $\delta_m^I$,
$$
 \log\log(1/\delta_n^E)=n\log\rho+O(1),\qquad
 \log\log(1/\delta_m^I)=m\log(1/\lambda)+O(1).                \tag{1}
$$
Indeed at an exterior root the last positive input is $\delta^{1/\rho}$. At every preceding step the positive output $z$ is at least this large and the previous input satisfies $x^\rho=z+\delta\in[z,2z]$. Thus in minus-log coordinates each step multiplies by $\rho$ with additive error in $[0,\log 2]$, from a uniformly positive initial value. For the interior, $s\ge\delta$ gives $s^\lambda\le s_{\rm next}\le2s^\lambda$. On iterating backwards the minus-log grows by factor $1/\lambda$ with bounded nonnegative additive error, starting at $-\log i_0>0$. This proves (1).

## 4. All nearby passages at a fixed positive point of the ray

The rest of the proof is local about **each** point of this punctured ray. Neighborhoods may shrink arbitrarily rapidly as $\delta\downarrow0$. This distinction avoids any need to extend one normal form uniformly through all the events.

Keep the two heart strips. Near the given parameter the free tear output of $L$ goes to a sink, except that at an interior event it goes to $I$ with both continuations from $I$ going to sinks. The exterior marked input follows a finite regular itinerary away from the singular branches, except for a possible final connection. At an exterior event it enters the free incoming side of $L$. At a through event it goes directly to $I$ after the finite passages. In the through case the connection gives a separate transverse sheet. These statements follow by continuous dependence for the finitely many regular passages of §3, including either side of each simple event. The other free branches are confined to node basins.

For clarity about completeness, at the fixed parameter the only recurrent graphic that needs to be retained is the heart. Inside the tear all return magnitudes increase until exit, outside they decrease until a skip or arrival at the graph, and the heart-side orbits pass from source to sink. At an extra connection there is no return from $I$ or to $E$. One may take small saddle boxes and connecting strips around the two heart edges, and trapping and backward-trapping disks for the sinks and sources. Any other orbit off the graph at this parameter either enters a trapping disk forward or a backward-trapping disk backward, except for the listed connecting orbits. A neighborhood of each such additional connection outside the heart boxes admits only a one-way passage: the input from $E$ comes from source basins on both sides, and the exit to $I$ goes on to sink basins on both sides. The same observations in small boxes around $E,I$ follow by following their other branches. This covers the complement of the heart neighborhood by finitely many open sets by compactness. In particular a periodic orbit of nearby fields cannot visit that complement. The only new possible saddle connections use the heart passages, or the separate through sheet. Equivalently one can truncate the finite passages as soon as the orbit reaches a node disk or the next saddle box.

Use $c$ instead of the third parameter near an event, keeping $a,B$. At a through event take the signed final discrepancy at the target, so the sheet is $c=0$. At an interior event the preimage of the target on the free outgoing branch section is $t=-\delta+c$. Thus the direct connection is $c=0$ and an exit via $x<0$ connects to $I$ precisely if
$$
 c=(-x)^\lambda.                                              \tag{2}
$$
At an exterior event let $c$ be the arriving $t$ coordinate. Then $c=0$ is the direct connection to $L$, $c<0$ exits, and $c>0$ starts at $y=-B-c^\lambda$. Simplicity in §3 justifies the coordinates. At an ordinary point retain $\delta$ as the free coordinate. In these descriptions the finite pieces used for defining $c$ have no intermediate zero section hit. A transit close to a zero of $t$ from the free incoming side can exit through $y$ as specified, but the free outgoing passage cannot return to that same input in the chosen neighborhood.

### 4.1 The two-variable diagram

The two direct connections are $a=0$ and $B=0$. For $B\le0$ an $x>0$ passage exits to the heart sink. For $B>0$ put
$$
 h=B^{1/\lambda},\qquad g=B^\mu,\qquad
 P(x)=a-(B-x^\lambda)^\mu,\quad 0\le x\le h.
$$
Thus $0<g<h$ for small $B$. The endpoints are tests for a connection, with $x=0$ landing at $L$ and $x=h$ landing at $M$. The branch from $M$ starts at $a$ and the branch from $L$ through the heart starts at $P(0)=p=a-g$. A negative result exits via the free output side and a result greater than $h$ goes to the heart sink. Starting iteration at the formal endpoints $h,0$ gives exactly these two starting values.

$P$ is strictly increasing and strictly concave inside, its derivative decreasing from infinity to zero. Put
$$
 f(B)=\min_{0\le x\le h}\big\{x+(B-x^\lambda)^\mu\big\}.
$$
The unique minimum is interior and $0<f(B)<g<h$. The only nonhyperbolic cycle occurs at $a=f(B)$, a fold because $P''<0$ and $\partial_aP=1$. All cycles correspond to interior fixed points, since increasing interval maps have no higher periods. The two endpoint loops are $a=g$ and $a=h$.

There are exactly two infinite lists of further connection curves, in addition to the direct connections and loops.

* **Below the fold.** For $0<a<f(B)$ the orbit from $h$ decreases until it leaves on the left. The equations $P^j(h)=0$ with all intermediate values interior give an increasing sequence $a_j(B)\uparrow f(B)$, starting with $a_1=0$. Indeed increase $a$ from a preceding root, where the next formal value is $a-g<0$, up to $f$, where the orbit stays strictly above the double fixed point. All iterates increase strictly with $a$. No smaller limit is possible, since any fixed $a<f$ exits in finite time. The branch from $0$ immediately exits on the left throughout this range.
* **Above the $M$ loop.** For $a>h$ the orbit from $0$ increases until it leaves on the right. The roots $P^j(0)=h$ form a decreasing sequence $d_j(B)\downarrow h$, starting at $d_1=h+g$. At $a=h$ the iterates increase strictly toward $h$ without reaching it. At a preceding root the next formal value is $a>h$. This gives existence, uniqueness and the limit as before. The branch from $h$ immediately leaves on the right.

In the intervening range $f\le a\le h$ the upper fixed point (including the endpoint at $h$) stops the orbit from $h$ from reaching zero. The orbit from zero either leaves immediately, connects at $p=0$, or stays below a fixed point. For $a<0$ both branches leave immediately. This exhausts the possibilities. The roots depend continuously on $B>0$ by the strict inequalities and monotonicity, and tend to zero with $B$. Convergence of each list to its wall is uniform on compact $B$ intervals by monotonicity and continuity. Each individual root is simple in $a$ because each final step adds $a$ with coefficient one and the preceding intermediate derivatives are positive.

### 4.2 Additional sheets and the finite sides

At an interior event one adds $c=0$ and (2) for each negative last hit of a heart branch. Near $a=f$ on the side $a\ge f$ the only possible negative hit is the immediate $p$ from $L$ when $p<0$. Near $a=h$ there are no negative last hits on either side, since $p>0$ and the positive iterates stay positive.

At an exterior event add $c=0$. If $c>0$, use the test $y=-B-c^\lambda$. A zero gives a connection to $M$, a positive value exits, and for a negative value the next coordinate is
$$
 x_E=a-(B+c^\lambda)^\mu .
$$
For $B>0$ it satisfies $x_E<p$. Near $a=f$ it is negative, so there is no extra connection there beyond $c=0$. Near $a=h$ on the side $a\le h$, a positive $x_E<p$ stays below the upper fixed point and positive thereafter. An immediate zero gives just one extra test. On the side $a>h$ a positive input reaches the right exit in no more iterations than the orbit from zero, with equality at the endpoint interpreted as a connection.

All descriptions away from the two limiting walls and their common edge are locally finite tests. For example, away from the limits a compact range in either escaping region is bounded by fixed finite exit indices. Along $B=0$ with $a\ne0$, for small positive $B$ both $h,g$ are negligible compared to $|a|$. The extra exterior input can also be near zero there, but one subsequent iteration already exits if it enters the shrinking interval. On the non-escaping side adjacent to each limiting wall the tests are finite up to that wall by the preceding paragraphs. The through sheet adds only $c=0$.

For use below, finite tests in these coordinates give finitely many complementary components in small boxes, including on those finite sides. Indeed they involve inequalities, fixed real powers of positive variables, and finitely many compositions. The minimum defining $f$ is definable by quantification. These are sets definable in the real exponential field, so the finiteness follows from [Wilkie, §5.2, Theorem 5.2](https://smf.emath.fr/system/files/2017-08/smf_ast_326_131-142.pdf#page=11) and cell decomposition. The infinite lists themselves are never assumed definable.

The set just listed is the bifurcation set $D$. Outside it the finitely many cycles and equilibria are hyperbolic and there are no saddle connections, so the sphere flow is structurally stable by the [Peixoto criterion](https://mat.upc.edu/en/people/immaculada.baldoma/teaching/quantitative-and-qualitative-methods/structural_stability.pdf/%40%40download/file/Structural_Stability.pdf#page=20). The nonwandering condition also follows from the one-way passages and monotone return map. Conversely the listed singular portraits have a saddle connection or a semistable cycle. Neither occurs in the complement, which is dense by the explicit tests. In any open box first choose $B>0$ or $B<0$ and then $a$ outside the countable list for that $B$. At this pair only countably many free coordinates are forbidden, since each additional finite itinerary gives at most one such value by strict order. This also shows instability when perturbations are required to be $C^3$ small.

## 5. Reading the ray from the unlabelled set

For an arbitrary closed diagram in a three-dimensional base use the following two intrinsic sets.

* $A$ consists of points $q$ for which there exists an open neighborhood $O$ such that every smaller neighborhood of $q$ meets infinitely many distinct connected components of $O\setminus D$.
* $J$ consists of points $q$ admitting arbitrarily small open neighborhoods $O$ for which infinitely many components of $O\setminus D$ have $q$ in their closure.

In the definition of $A$, once one neighborhood works every smaller open neighborhood works, by restriction of the components. Both definitions are invariant under ambient homeomorphisms of germs.

In the neighborhoods of §4, $J$ is exactly the punctured line $a=B=0$ locally, and $A$ consists of that line and the two open half-surfaces
$$
 F:\ B>0,\ a=f(B),\qquad H:\ B>0,\ a=h(B).
$$
The free coordinate is unrestricted in each local chart.

Here are the details. At a point of either open half-surface the corresponding list cuts off infinitely many strips in every local box with $B$ bounded away from zero. Each strip contains complementary points arbitrarily near the wall as the index increases, and one cannot cross its boundary in the box. Thus the point is in $A$. No *fixed* strip has the point in its closure, by continuity and strict separation at the given $B$. On the other side only finitely many components occur in a small box by §4.2. Thus it is outside $J$. This reasoning excludes spurious components from irregular choices of neighborhood: inside a given sufficiently small $O$ take a still smaller box around the point. Every component adhering from the finite side must meet one of that box's finitely many finite-side components. On the infinite side the bounding sheets run across the larger coordinate neighborhood, so no one component in $O$ can visit different strips. At other points off the line the finite-box argument excludes even $A$.

At a line point each of infinitely many fixed strips reaches the point in closure as $B\downarrow0$. One may use the strips between successive $a_j$ for $j\ge2$. They cannot connect around their ends in a small box because $B=0$ is in $D$ and each bounding sheet runs across $B>0$. To see actual adhering components in the presence of extra sheets, take the midpoint of a fixed strip and let $B$ decrease to zero, with the free coordinate fixed at the line value if there is no extra event. At an event let $c$ tend to zero from below instead. For interior events all additional tests in (2) require positive $c$, and for exterior events $c<0$ exits. A through event just excludes zero. These paths give different components with the same point in closure. This proves both local descriptions.

### 5.1 An intrinsic mark on one of the two sides

Let $Q$ be the locus where the ambient pair is locally a line times five distinct radial half-lines in a transverse plane, with the corresponding ambient line times plane. In particular a smooth sheet or an ordinary crossing of two sheets is not in $Q$, as the respective local complementary sector counts are two and four. Form
$$
 K=(A\setminus J)\cap\overline Q .
$$
At a line point there are two local sides of $A\setminus J$. Mark a side if $K$ on that side accumulates at the line point. This operation uses no labels. We now verify the rule:

| Event on the ray | Marked side |
|---|---|
| interior | $F$ alone |
| exterior | $H$ alone |
| through or ordinary | neither |

At an interior event fix $B>0$ small. At $a=a_j(B)$, $j\ge2$, $c=0$, the two sheets are the arriving $M\to L$ and the outgoing $L\to I$. In coordinates $w=P^j(h),c,B$, the simple arrival is $w=0$. When $w<0$ there is also exactly the sheet $c=(-w)^\lambda$ in the quadrant $w<0,c>0$. On the other side, a further iterate of small positive $w$ tends to $p<0$, separated from zero for this fixed point. Any other direct negative hit is also separated from zero. Thus only the two crossing sheets and this additional half-sheet occur locally. Straightening the power by a signed power homeomorphism gives exactly five pages. Taking $j\to\infty$ puts $(f(B),B,0)$ in $K$ in the order $(a,B,c)$. These points approach the event. Near every point of the opposite wall $H$ in this event chart the only extra sheet is $c=0$, by §4.2. Off the wall this gives at most ordinary crossings there and the wall itself is in $A$, so no such point is in $\overline Q$.

At an exterior event use $a=d_j(B)$ and $c=0$, taking large $j$. The two sheets are $E\to L$ and $L\to M$. Write $w=P^j(0)-h$. The input for $c>0$ replaces the first value $p$ by $x_E<p$. Near this fixed root the continued last value
$$
 P^{j-1}\big(a-(B+c^\lambda)^\mu\big)-h
$$
is strictly increasing in $a$ and strictly decreasing in $c^\lambda$, with nonzero derivatives in those variables at the root. All intermediate hits are interior. Its zero gives one additional half-sheet in $w>0,c>0$. For $c<0$ the external branch exits. Near the last endpoint $h$ a further interior step would be near $a>h$, strictly beyond the endpoint for the fixed root. There are no further sheets there. The implicit function theorem in the variable $c^\lambda$ and signed power straightening give five pages. Hence $(h(B),B,0)$ lies in $K$. In contrast near the fold $p<0$ and $x_E<p$ for every positive $c$, so only the direct sheet can be added. As above the opposite side is unmarked.

For completeness there are secondary intersections away from $c=0$. Fix $B>0$ throughout this check and work in a tail of the sequence.

* In the interior chart at $a=a_j$ a direct negative hit $p=a-g$ gives a sheet $c=(g-a)^\lambda$. For $w=P^j(h)>0$ small the extra negative hit $P(w)$ contributes $c=(-P(w))^\lambda$ strictly below that sheet, approaching it from one side as $w\downarrow0$. For $w<0$ the hit $w$ itself gives a sheet tending to $c=0$ instead. The extra page at positive $c$ therefore attaches along $a=a_j$, $c=(g-a_j)^\lambda$. In coordinates transverse to this curve, subtract the direct sheet and straighten the additional one-sided graph by taking a signed power in $w$. Its limit lies on $F$ at $a=f$, $c=(g-f)^\lambda$.
* In the exterior chart $x_E=0$ is the sheet $c=(a^{1/\mu}-B)^{1/\lambda}$ near $a=d_j$. At $x_E>0$ small the last test $P^j(x_E)=h$ has its zero on the side $a<d_j$ by strict increase in both arguments. With $x_E^\lambda$ as coordinate, the derivative in it at zero from the right is positive and the derivative in $a$ is positive, since all intermediate iterates are interior. This gives another page at $a=d_j$, $x_E=0$. For $x_E<0$ the input exits. The accumulation is on $H$ at $a=h$, $c=(h^{1/\mu}-B)^{1/\lambda}$.

These are the additional attachments to the terminal tests in the two tails. Before a first endpoint hit all earlier iterates are strictly interior. At a terminal zero the next limiting value is $p$ and at a terminal $h$ it is $a$, giving precisely the continuations just described or the $c=0$ cases above. No exhaustiveness assumption about isolated intersections elsewhere is needed: marking requires positive witnesses on one wall and the absence of accumulation on the *other* wall. The opposite-wall neighborhoods in §4.2 have no such pages, including for these secondary loci.

In an ordinary or through chart the two tails are plain sheets, possibly intersected by one independent transverse sheet. Neither wall is marked. These computations are local at fixed $B>0$ before taking $B$ to zero. In particular an extra five-page intersection on a finite part of the diagram would not suffice to mark a wall.

## 6. Counting without a privileged line or a preferred parameter

Along the punctured ray the two local sides continue in exactly two ways once an initial labelling is chosen, since in each of the preceding charts $A$ is topologically a plane with $J$ as a line and the two halves agree on overlaps. Thus there is a word, well defined up to a global interchange of letters and a finite initial segment, obtained by reading the one-sided marks in order toward the origin. The through events are invisible to this word, as required. Equation (1) gives the limiting ratio of the exterior count to the interior count as
$$
 R=\frac{\log(1/\lambda)}{\log\rho}.
$$
Indeed up to a cutoff $\delta$ each count is $\log\log(1/\delta)$ divided by its own step size, plus $O(1)$. The ratio is determined by the order of the letters alone. Retain the unordered pair $\{R,1/R\}$.

We spell out why an unknown image of the line cannot hide continuum many such pairs in one germ. Fix any representative of a diagram germ in a ball about its base point, with the point deleted. Take the relatively open subset of its intrinsic $J$ where $J$ is locally a one-manifold without boundary and $A$ is locally a plane with that line as diameter (as a pair in the subspace topology). Call this subset $J_0$. It is second countable and has at most countably many components, since it is a locally connected one-manifold. Each is a circle or an open interval. Any image of a sufficiently short punctured ray under a germ equivalence is an open connected subinterval of one such component and converges to the deleted point at one end. It cannot run to an interior point of the component, by uniqueness of limits in the ambient ball. A circle is compact and cannot have such an end. Each interval contributes at most two ends. Two tails going to the same end coincide after shortening, and their side labels differ at most by a single interchange on the common interval. Consequently each germ can account for at most countably many of the unordered pairs, even if there are other entirely different special loci close to the base point.

Finally fix $\lambda$ and vary $\mu$ over a small interval on which $\rho>1$, avoiding $R=1$ if desired. All models can be placed in a common open set of families meeting the three-connection stratum transversely, with distinguished parameter the nearby intersection. Indeed the three displacements on the short strips have invertible derivative in $(a,B,\delta)$ at the model, the saddles continue, and this intersection persists by the implicit function theorem. The auxiliary cap and section choices may be varied in small intervals to avoid the countably many coincidences for each $\mu$. The models themselves vary continuously before those exclusions: the linear boxes vary smoothly in their exponents, the gluing takes place on regular edges, and the caps can be attached with smoothly varying collars on the same sphere. One can also vary the eigenvalue in a fixed saddle square and match on regular flow-box collars. Arbitrarily small intervals of exponents and cap positions suffice.

There are continuum many different pairs $\{R,1/R\}$ in this collection. Each germ accounts for at most countably many, so there are at least continuum many types. There are at most continuum many families and parameter choices, by continuity on separable domains in countably many charts. This proves occurrence in the open set. A residual subset could miss a prescribed model collection, so this argument gives no genericity conclusion.
