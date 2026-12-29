# A cluster criterion and activity-ratio bounds for the asymmetric continuum Widom–Rowlinson gas

Denis Titov · PC-1532 · Written partial result

## 1. Statements

On $\mathbb R^d$, $d\ge2$, take the two Poisson activities $z>\beta>0$. Red denotes the more active species. Opposite colors must be at distance strictly greater than one. Interchange the names if the activities are reversed. Put $A=z/\beta$, $q=1/A$, and let $v_d$ be the volume of the unit ball. A distance-$s$ graph joins points at distance at most $s$. In particular the **unit graph** corresponds to Boolean balls of radius $1/2$.

The two stationary extremal laws $+$ and $-$ below maximize and minimize red in stochastic order. Let $r_\pm,b_\pm$ denote their red and blue intensities. Write $\theta_\pm$ for the intensity of red points belonging to infinite red unit components, with zero contribution from finite components.

**Theorem 1.** In every Gibbs state the blue unit graph has only finite components almost surely. The following bound holds:

$$
 \theta_+-\theta_-\ \ge\ (r_+-r_-)+A(b_- - b_+). \tag{1}
$$

In particular there is exactly one Gibbs law if and only if $\theta_+=\theta_-$. Nonpercolation of the red unit graph in $+$ suffices. These conclusions address all Gibbs laws, including nonstationary ones.

**Theorem 2.** Let $\lambda_d$ be the critical intensity of the homogeneous Poisson **unit graph**. Define $K_2=10$ and $K_d=2(3^d-1)$ for $d\ge3$. Uniqueness follows if

$$
 z\exp\!\left(-\frac{v_d}{K_d}\,\beta e^{-zv_d}\right)<\lambda_d. \tag{2}
$$

This includes $z=\lambda_d$ and, for every fixed $0<\beta<\lambda_d$, an interval of $z$ immediately above $\lambda_d$. No behavior of critical Poisson percolation is assumed.

**Theorem 3.** Independently of the absolute activity scale, uniqueness holds if

$$
 A\ge 23/2\quad(d=2),\qquad
 A\ge 5^d-3\quad(d\ge3). \tag{3}
$$

A dimension-independent argument with a dimension-dependent constant gives $A\ge 5^d-3$ also in the plane. Section 6 improves its planar factor from 22 to 11.5 by a finite rational certificate. These are sufficient bounds. No optimality or phase transition at their endpoints is asserted.

The target of PC-1532 remains open here outside the proved and previously known regions. In particular (1) still permits a jump of the infinite red component density where the red unit graph and the blue distance-two graph both percolate in the relevant extremal states.

### Inputs and comparison

We use the stochastic bounds and free/wired extremal area measures of [Dereudre and Houdebert, §§2.4–2.6, Propositions 2.1–2.5](https://arxiv.org/pdf/1807.04988). In detail, the red marginal has area parameter $\beta$ and activity $z$, and the corresponding blue conditional law is Poisson of intensity $\beta$ off the union of unit balls around red. The reversed statement holds with colors exchanged. The minimal and maximal red marginals exist, are stationary, and bracket every red marginal. Coupling ordered reds by inclusion and using a common Poisson process for the conditional blues gives the opposite order for blue. Equality of the two red intensities implies equality of the red marginals, since in an inclusion coupling the expected number of extra points in each bounded cube is zero. The conditional construction then gives uniqueness. The same reasoning applies to blue.

The area-disagreement argument in that paper uses distances up to **two** between centers in a single species. Their Proposition 2.7 uses a radius parameter $r$ for **balls**. Consequently (1) supplies the sufficient condition $z<\widetilde z_c^a(\beta,1/2)$ on the majority side, compared with $z<\widetilde z_c^a(\beta,1)$ there. The smaller connection distance makes the nonpercolation condition weaker. We do not assert strict separation of the two area thresholds or claim that every pair covered here is outside every earlier uniqueness criterion. The strict comparison in (2) is with the plain Poisson unit-graph test. The ratio criterion (3) has no unspecified large-activity constant.

## 2. Finite components and the jump inequality

In the union of both colors, the unit components are monochromatic. Given the uncolored positions, each finite component of size $n$ is blue with probability

$$
 p_n=\frac{q^n}{1+q^n}=\frac{1}{1+A^n}. \tag{4}
$$

Any finite family of such components has independent colors. Indeed, in a bounded window with prescribed exterior the ordered choices of labels of the interior positions carry product activity weights on the legal labelings. This follows by symmetrizing the two Poisson densities. Components completely inside the window with no edge to the exterior have the two weights $z^n,\beta^n$. Conditioning on the uncolored configuration and exhausting space proves the assertion for finite components, also when selected by their geometry. One can enumerate components by the first vertex in a fixed enumeration using bounded cubes. This argument assigns no color probabilities to infinite components.

Here is a separate exclusion of infinite blue components. Work first in either stationary extremal law. Let $Q=[-L,L]^d$, $L>2$, and surround it by a buffer of width two in the larger cube $Q'=[-L-2,L+2]^d$. For any event depending on the configuration in $Q$, its probability, even conditional on the exterior of $Q'$, is bounded by its probability in the free two-color gas on $Q$ times

$$
 \exp((z+\beta)|Q'\setminus Q|).
$$

For the numerator, drop all restrictions involving the buffer and integrate it out. For the denominator retain only the term with empty buffer, where the whole free gas in $Q$ is legal. The same normalization of Poisson weights is used in both estimates.

Among components of the unit graph restricted to $Q$, at most $c_d L^{d-1}$ meet the inner boundary strip of width one. Pick a representative in the strip from each. Their radius-$1/2$ balls are pairwise disjoint and confined to a thickened boundary strip of volume $O_d(L^{d-1})$. Conditional on all uncolored positions in the free gas, a specified subset of these components with at least $m$ points in total has probability at most $q^m$ to be entirely blue. Hence the probability of at least $m$ blue points in boundary components in the original law is at most

$$
 \exp((z+\beta)|Q'\setminus Q|)\,2^{c_d L^{d-1}}q^m.
$$

Every point of an infinite blue component in $Q$ belongs to such a restricted boundary component. With $m=\lceil\varepsilon |Q|\rceil$ the bound tends to zero. The normalized count is uniformly integrable by the Poisson upper bound on the blue marginal. By stationarity the infinite-blue intensity is zero. A countable exhaustion excludes any infinite blue component almost surely. The maximal blue marginal bounds all the others, so the conclusion applies to every Gibbs law.

For either extremal law let $b_n$ and $r_n$ denote intensities in finite components of size exactly $n$ of the corresponding color. Equation (4) gives $b_n=q^n r_n$. In an inclusion coupling of blue configurations, each retained blue point belongs to a component at least as large in the larger configuration. Since all blue components are finite, the sum over blue points in a test cube of the increasing weight $A^{|C|}-A$ increases under inclusion. This unbounded weight is legitimate by truncation and monotone convergence. Its mean per unit volume is exactly

$$
 \sum_{n\ge1}(A^n-A)b_n=r-\theta-A b,
$$

which is finite. Its mean in $-$ is at least that in $+$. Rearranging gives (1). In particular any failure of uniqueness requires a strict increase in the infinite red intensity. This proves Theorem 1.

## 3. Independent holes and pivotal points

By the Poisson lower bound of Dereudre and Houdebert applied to the blue marginal, blue dominates a homogeneous Poisson process of intensity $b=\beta e^{-zv_d}$. Using the conditional red law, couple red below a Poisson process of intensity $z$ with points removed in closed unit balls around an **independent** Poisson process of intensity $b$. Indeed, first couple the blue process with the lower process, then draw the red candidate process independently. Only the lower process is used for the holes in the dominating configuration.

In a bounded window $D$ let $F(u,t)$ be the probability of a unit-graph path between two prescribed target sets in $D$, using candidates of intensity $u$ in $D$ and holes of intensity $t$ centered in $D+B(0,1)$. Targets are hit by vertices. Use the same path rule throughout. If the event occurs, call a retained point pivotal when removing it destroys the event. Write $N$ for their number, setting $N=0$ on failure, and $J(y)$ for the indicator that adding one hole at $y$ destroys a success. Then

$$
 u F_u=\mathbb E N,\qquad -F_t=\mathbb E\int J(y)\,dy.
$$

For the first formula thin candidates independently at rate $\delta$ and use the first-order loss, then divide by $\delta$. For the second, superpose holes of intensity $\delta$. Multiple changes cost $O(\delta^2)$ by finiteness of the second moments in these bounded sets. Differentiability follows also from the locally uniformly differentiable Poisson series.

All pivotal vertices lie on a shortest successful path. Every two nonconsecutive vertices of this path have distance greater than one, since otherwise a shortcut is available. Inside a unit ball, each parity of the path thus has at most $3^d-1$ vertices, by packing radius-$1/2$ balls in the radius-$3/2$ ball. The volume inequality is strict since the mutual distances in each finite set are strictly greater than one, so the radii can be increased a little in the same comparison. In the plane each parity has at most five vertices. Two nonzero vectors of length at most one at angle at most $\pi/3$ have separation at most one, and a vertex at the center leaves room for no others of its parity.

A unit ball containing any pivotal vertex destroys success. Thus the number of pivotal vertices in that ball is at most $K_d J(y)$. Integrating the pointwise inequality gives

$$
 v_d u F_u\le -K_d F_t.
$$

Along $u(t)=z\exp((t-b)v_d/K_d)$, $0\le t\le b$, the derivative of $F(u(t),t)$ is nonpositive. Consequently

$$
 F(z,b)\le F(z e^{-bv_d/K_d},0). \tag{5}
$$

For a fixed inner cube, take a target outside a growing concentric cube, stopping paths at the first exit and allowing a one-unit outer margin in $D$. Under (2) the right side tends to zero by Poisson nonpercolation and local finiteness. Apply (5) and take a countable exhaustion of the inner cube. This proves nonpercolation of red in $+$ and hence Theorem 2.

## 4. Why absence of blue distance-two percolation suffices

For clarity, a two-sample argument gives exactly the implication needed for Theorem 3. Take independent draws from $+$ and $-$. Forget the sample labels for a moment and keep the species. Almost surely no positions coincide. Make a graph joining **opposite** species within distance one in this pooled configuration. Each edge goes between samples, so on a connected component all red vertices belong to one sample and all blue vertices to the other. An infinite component would imply an infinite blue distance-two component in one sample. Indeed, a locally finite infinite connected graph contains a ray, and consecutive blue vertices along that ray have separation at most two.

Suppose such blue percolation has probability zero in both laws. Every component in the pooled graph is finite. For each component lying inside a bounded window and disconnected from its exterior, switching its sample labels preserves the two-sample conditional weight. Given the exterior in both samples and the interior colored positions without their sample labels, the two admissible orientations of the component have identical products of activities. This uses the product DLR law, and works even for two different Gibbs states. It also covers isolated points. Thus the expected signed red count in a fixed test cube from components wholly contained in the window is zero. Exhaust space and use domination by the sum of the two counts in the test cube. One obtains $r_+=r_-$ and uniqueness.

## 5. Bounding blue chains on any uncolored geometry

Fix the uncolored positions. Use finite **unit** components as vertices of an auxiliary graph. Join two vertices if some two member points have distance at most two. Infinite unit components can be discarded, since they are red almost surely. By (4) we have independent blue marks with probabilities $p_n$ on the vertices of size $n$.

The degree of an $n$-vertex is at most $Mn$ where $M=5^d-2$. For one member point choose one representative from each neighboring component within two of that point. All representatives and the original point have mutual separations greater than one. The same strict volume comparison as in §3 gives fewer than $5^d$ points. Sum over the $n$ possible members. In particular this graph is locally finite.

An infinite blue component would contain arbitrarily long blue paths without chords in this graph, by taking shortest paths **within the blue subgraph**. All chords between vertices on such a path would also be blue edges. Fix a directed edge into the current component $C$ of size $n$ from the predecessor $P$. Write $D$ for possible next vertices, excluding the predecessor and its neighbors. An edge weight $w(P,C)$ uniformly bounded above and away from zero gives a convenient sufficient test:

$$
 p_n \sum_D w(C,D)\ \le\ \eta w(P,C),\qquad \eta<1. \tag{6}
$$

To see this, sum the products of the mark probabilities over simple chordless continuations, including the mark at $C$ and excluding the predecessor's mark. With no further edge this sum is at most $w(P,C)/\inf w$. Induction on the number $k$ of further edges gives the bound $\eta^k w(P,C)/\inf w$, since further exclusions only decrease the sum. The products used for actual paths are exact by independence and distinctness. The union bound and countability exclude every infinite blue component.

For $A\ge M-1$ use $w=1$. At a singleton the left side of (6) is at most $(M-1)/M$. At size $n\ge2$ it is bounded by $Mn/A^n\le 2M/(M-1)^2<1$ since $M\ge23$. This proves the general bound. The next section uses only the planar geometry to improve (6).

## 6. Planar packing certificate

Let the length of an auxiliary edge be the minimum distance between its two finite components. Divide $(1,2]$ into twelve intervals $I_j=(1+(j-1)/12,1+j/12]$, in increasing order. Give an edge of length in $I_j$ weight

$$
 (w_1,\ldots,w_{12})=(126,137,137,137,145,146,148,157,159,160,161,161).
$$

For $n\ge2$ the left side of (6), divided by its incoming weight, is at most

$$
 \frac{23 n\cdot161}{(1+A^n)126}
 \le \frac{46\cdot161}{(1+(23/2)^2)126}<1
$$

when $A\ge23/2$. Here $n/(1+A^n)$ decreases for $n\ge2$ in this range.

For a singleton at the origin choose the nearest point of $P$ at $(-a,0)$, $a\in I_i$. From each allowed $D$ take its nearest point to the origin, of radius $r\in I_j$ and angle $\phi\in[-\pi,\pi]$. It must be more than two from $(-a,0)$, else $P,D$ form a chord. With $u_j=1+j/12$ this gives

$$
 |\phi|<\arccos\!\frac{4-a^2-r^2}{2ar}
 \le\alpha_{ij}=\arccos\!\frac{4-u_i^2-u_j^2}{2u_i u_j}.
$$

The cosine argument decreases in each variable on this square. Two representatives of radii in $I_j,I_k$ must have mutual separation greater than one. Their absolute angle difference is therefore at least

$$
 \delta_{jk}=\arccos\!\max_{r\in\partial I_j,\ s\in\partial I_k}
                       \frac{r^2+s^2-1}{2rs}.
$$

Indeed, the cosine expression is separately convex in the radii on $[1,2]$. Using the unwrapped difference is safe because it is at least the smaller circular separation. All corner arguments in this last maximum are at most one.

**Finite verification.** Use integer ticks $h=\lfloor128\phi\rfloor$, lower gaps $g_{jk}=\lfloor128\delta_{jk}\rfloor$ and caps $b_j=\lceil128\alpha_{ij}\rceil$ in row $i$. Sort by the actual angles. The ticks lie in $[-b_j,b_j]$ and the later tick of any ordered pair is at least the earlier one plus $g_{jk}$. This relaxation permits extra lists.

A vector $l$ records the earliest allowed next tick in each bin, initially $-b$. With bin $j$ chosen next, placing it as early as possible can only ease later constraints. Its new lower bounds are

$$
 l'_k=\min(b_k+1,\ \max(l_k,l_j+g_{jk})).
$$

The maximum remaining weight is the maximum of zero and $w_j$ plus the value at $l'$ over choices $l_j\le b_j$. This is a terminating recurrence as $g_{jj}>0$ and each state coordinate is bounded and nondecreasing. The initial values in order of the incoming bin are

$$
 H=(1562,1699,1699,1699,1803,1814,1833,1953,1975,1986,1997,1997).
$$

The included [certificate](check.py) verifies every rounding comparison rationally on $[0,3]$ radians. The cosine series through degree 22 and through degree 24 bracket the value by the alternating tail. The exact corner value one gives a zero gap. All other floor and ceiling decisions are checked by strict inequalities. The [output](checks.txt) gives $25w_i-2H_i\ge19$ in every row. At $A=23/2$ one has $p_1=2/25$. Thus all singleton ratios $p_1 H_i/w_i$ are strictly below one, also for larger $A$. Together with the nonsingleton estimate this proves (6), hence Theorem 3.

## 7. Remaining issue

The unit-graph argument compares an increasing observable of finite blue components with a difference of red densities. It does not prove continuity of the infinite red intensity. The alternating-graph argument controls connections by a worst-case packing bound. Close to equal activities the singleton mark probability approaches one half, and that contraction test loses its force. A proof throughout the open region still needs to rule out the jump in (1) or control alternating paths there. All the conclusions above are for the original two-color specification.
