# Integral tripartite forms by link elimination and shared four-set capacities

Denis Titov · Independent researcher · PC-90326

## Scope and statement

Use the static minimum-cut model with physical label set $V$ and fixed purifier $O$. Take **any** integral superbalanced valid inequality $Q=\sum q_J S_J\ge0$. Set $q_\emptyset=-\sum_{J\ne\emptyset}q_J$ and write
$$
 P=\sum_{J\subseteq V}q_J x_J,\qquad x_J=\prod_{i\in J}x_i,\qquad
 F(K)=-\sum_{J\supseteq K}q_J\quad(K\ne\emptyset).
$$
Thus $F=0$ on singletons and pairs. We use the coordinates and the elementary interval observation of [Zhang and Cui (ZC), §§2,6](https://github.com/DelicateNorman/marked-tripartite-form/blob/efbd809ab3b169aeb9c89b6c6b30cac4ad709b5b/proof.md).
The desired summand $x_W\prod_{i\in T}(1-x_i)$, $|T|=3$, $W\cap T=\emptyset$, contributes one unit on exactly the interval $T\subseteq K\subseteq T\cup W$ in $F$. This follows by expansion and cancellation. Matching all these coordinates matches the original polynomial since $P(\mathbf1)=0$. Setting an indeterminate to one deletes a region and restricts $F$ to the surviving labels. This preserves validity by isolating that terminal, and preserves integrality and superbalance.

We prove two results in the given labeling. Neither needs facetness, rescaling or averaging.

**Theorem 1 (elimination).** Form the triple hypergraph $F(T)>0$ on three-sets. A vertex $b$ can be deleted whenever its link (edges $ij$ with $F(bij)>0$) has no two vertex-disjoint edges. The deleted part $P-P|_{x_b=1}$ has an integral tripartite form with $b$ in every main triple. Thus if such deletions exhaust the hypergraph the conjectured conclusion holds at arbitrary order. More generally, it suffices to solve the remaining labeled polynomial. Section 2 gives a stronger test by splitting on isolated labels in the link.

**Theorem 2 (a flow criterion through order five).** Suppose $F$ vanishes above size five and every triple lies in at most two positive four-sets. Write $d_V=F(V)$ for a positive five-set (locally reusing $V$ for a five-set), and $u_U=F(U)$ for a positive four-set. Join distinct positive five-sets if they share a positive four-set. On **each component containing an edge**, make a network:
- send $2d_V$ from the source to each five-set $V$,
- give each arc $V\to U$ for $U\subset V$ capacity $d_V$,
- give each arc from $U$ to the sink capacity $u_U$.

An integral tripartite form exists **if and only if** these networks can send the entire supply. Isolated five-sets require no test. In particular the conclusion holds whenever each component is a tree or has just one cycle. Theorem 2 can be used after any deletions from Theorem 1. Section 4 in fact handles every integral valid restriction to at most five labels.

These are partial results for the general facet question. No inference from existence of a tripartite form to graph validity is used.

## 1. Centered cuts and exact conditioning

Expand
$$
 P=P|_{x_b=1}+(1-x_b)R,\qquad R=\sum_{S\subseteq V\setminus\{b\}}r_S x_S .
$$
Here $r_S=-q_{S+b}$, with $+$ denoting adjunction. Superbalance gives
$\sum r_S=0$ and $\sum_{S\ni i}r_S=0$ for each $i$. Call these the zero constant and first moments. Put $G(K)=\sum_{S\supseteq K}r_S=F(K+b)$.

Use a graph with two pinned terminals on opposite sides 0 and 1 and ordinary inputs $i$ placed on the one side exactly for $i\in S$. Let $f(S)$ be its minimum cut. We need
$$
 \sum_S r_S f(S)\le0\quad\text{for every such graph}. \tag{2}
$$
This is the sign convention for validity of the null reduction on $b$. We include a direct construction to keep track of exact conditioning. For a Boolean majority of three inputs add a bulk vertex with three equal incident input weights. Choose those weights greater than the total of its other incident weights. Flipping a wrong output strictly lowers the cost, whatever the states of the other neighbors. In any finite acyclic circuit supplying a graph, weights can be chosen from outputs back to inputs. Parallel edges can be merged. Each gate then has a deterministic input-dependent cost.

Use $b$ as the one pin, $O$ as zero, and replace graph input $i$ by $\mathrm{maj}(i,b,O)$. Each gate cost depends on at most two physical labels, so its pairing with $q$ is zero by the value at one and superbalance. If $b$ is absent, all graph terminals are zero. If present, the graph costs $f(S)$. The full pairing is $-\sum r_S f(S)$, proving (2). The graph supplied by the gates may have arbitrary internal vertices. Its weights are fixed before choosing the gate weights.

For any array with zero constant and first moments satisfying (2), we have
$$
 G(K)\ge0\quad (|K|\ge2),\qquad
 (k-2)G(K)\le\sum_{i\in K}G(K-i)\quad(k=|K|\ge3). \tag{3}
$$
Indeed a star with unit edges to $K$ and weights $w_0,w_1$ to the pins has cost
$w_1+s-2(s-h)_+$ with $s=|K\cap S|$, $2h=k+w_0-w_1$. Arbitrary $h$ can be used. At $h=k-1$ the hinge is the indicator of $K\subseteq S$. At $h=k-2$ it is the sum of the indicators of the immediate subsets minus $(k-2)$ times the indicator for $K$. This proves (3). In particular zero pair moments on a set force all its moments of higher orders to vanish. By Boolean inversion the array pairs to zero with **every** function depending only on that set.

**Conditioning lemma.** If $z$ is isolated in the positive pair graph of $G$, each of the two arrays $(r_S)_{z\notin S}$ and $(r_{S+z})_{z\notin S}$ has zero constant and first moments and satisfies (2) on the other labels.

The moments follow by $G(z)=G(iz)=0$. For the slice with $z$ present, replace each input $i$ of the test graph by $i\wedge z$ using majority with zero. Each gate cost depends just on $i,z$ and vanishes in the pairing. When $z$ is absent the graph cost is constant and that slice has sum zero. This proves the desired test for the present slice. For the absent slice use $i\vee z$ by majority with one, making the graph cost constant when $z$ is present. This proves the lemma. It also explains why just discarding the coefficient rows containing an arbitrary region would be unsafe.

By (3) each new pair moment is nonnegative, and the two sum to the old moment. Thus a missing edge stays missing. Split repeatedly as needed. To recombine $R=R_0+x_z R_1$, add $z$ to the conditioning word for terms of the second slice only, preserving all integer multiplicities.

## 2. Peeling a link

It suffices to write $R$ as a nonnegative integral sum of
$x_W(1-x_i)(1-x_j)$ with $W$ avoiding $i,j$. The empty pair graph gives the zero array by (3) and inversion. A nonempty graph with pairwise intersecting edges is a star or a triangle, with possible isolated vertices. Indeed if $ab,ac$ are present, an edge avoiding $a$ must be $bc$, and no further edge can then meet all three except these three.

**Star.** Let $a$ meet all edges. By (3) and inversion $R|_{x_a=1}=0$, so $R=(1-x_a)D$ with integral $D=\sum d_S x_S$ independent of $a$ and $\sum d_S=0$ by the first moment at $a$. For every upper family $\mathcal U$ of subsets of the other inputs we claim
$$
 \sum_{S\in\mathcal U}d_S\le0. \tag{4}
$$
Realize the indicator $g$ of this family by a monotone formula (OR of the ANDs for minimal members, with constants allowed). Use majority gates with pins for AND and OR. Add a unit edge between its output and $a$. All gate costs are independent of $a$ and cancel in $R$. In (2) the edge contributes $\sum d_S(g(S)-(1-g(S)))=2\sum d_Sg(S)$. This proves (4).

Supply $d_S$ copies at each positive coefficient and demand $-d_T$ at each negative one. Match supplies to supersets. For any set of supply locations their upper closure has at least as much demand by (4), exactly the Hall bound, also for subsets of the copies. Total masses agree. For each matched $S\subsetneq T$ telescope $x_S-x_T$ along a saturated chain. Each step gives $x_W(1-x_i)$. Multiplying by $1-x_a$ proves the claim. This works without any bound on the conditioning size.

**Triangle.** Apply the conditioning lemma to isolates until only three vertices remain, allowing smaller stars along the way. On three labels put $y_i=1-x_i$. Then
$$
 R=\sum_{i<j}G(ij)y_i y_j-G(123)y_1y_2y_3 .
$$
By (3), $0\le G(123)\le\sum_{i<j}G(ij)$. Select exactly $G(123)$ of the pair copies and multiply each selected copy by the remaining $x_k=1-y_k$. This realizes the polynomial integrally.

Multiplication by $1-x_b$ and restoration of the deleted labels prove Theorem 1. The same proof works if splitting on isolated inputs first gives **different** intersecting pair graphs in different slices. Deleting a physical label for the next elimination uses $x_b=1$, whereas the slice operation in the lemma keeps both coefficient arrays.

For example a positive triple family entirely through one label $a$ admits successive deletions of every other label. Higher nonzero upper sums need no explicit bounds on their sizes. A concrete all-order test is the MMI grouping
$(1-x_a)(1-x_A)(1-x_B)$ for disjoint nonempty blocks $A,B$ avoiding $a$. Its top moment has order $1+|A|+|B|$. This familiar example illustrates the range, not a new MMI formula.

## 3. The two roles of a four-set

Turn now to Theorem 2. Positivity of $F$ follows either by (3) with an arbitrary $b$ in the set or by ZC's star. A term with a five-set top consumes one unit at that top, one at the bottom triple and one at each of the two intermediate four-sets. Call it a double. A four-set top consumes its own unit and one triple unit, a single. A three-set top consumes just itself. There can be no term with a larger top by nonnegativity.

For any positive four-set $U$, the unit four-spoke star as in ZC gives
$$
 \sum_{T\subset U,\ |T|=3}F(T)\ge 2u_U. \tag{5}
$$
Indeed the cost is $s-2(s-2)_+$, with hinge $\binom{s}{3}-2\binom{s}{4}$. Assume all the doubles have been assigned without exceeding any capacity. If a used triple lies in a positive $U$, the degree bound of two implies that $U$ was one of its two charged four-sets. Thus if $m$ units were charged at $U$, the residual triple sum at $U$ is at least $2u_U-m\ge 2(u_U-m)$. Summing over any collection of positive four-sets counts each neighboring triple at most twice. Hall now assigns the residual singles, exactly as in ZC §6 but with the depleted capacities. Unused triples are stand-alone terms. A triple used for doubles at two distinct five-sets would have two different pairs of positive four-set supersets since the union of a pair determines the five-set. This too is impossible. Hence triples used for doubles in different five-sets can never contend. The remaining issue is simultaneous use of the **four-set** capacities.

## 4. One five-set has an integral choice

Fix a positive five-set $V$. Abbreviate $d=F(V)$, $u_i=F(V-i)$ and $t_{ij}=F(V-\{i,j\})$. A double using the triple missing $i,j$ uses the endpoints $i,j$ in this notation. It suffices locally to find a capacitated matching of size $d$ on five vertices with edge bounds $t_{ij}$ and degree bounds $u_i$.

In addition to $\sum_{j\ne i}t_{ij}\ge2u_i$, we have
$$
 \sum_i u_i\ge3d,\quad \sum_{j\ne i}u_j\ge2d,\quad
 \sum_{l\ne i,j}u_l\ge d,\quad
 u_i+u_j+\sum_{\{k,l\}\subset V-\{i,j\}}t_{kl}\ge2d. \tag{6}
$$
For a star on $V$ write $s$ for the total selected physical weight. For the first three tests give zero, one or two marked labels weight two, all others weight one, and choose the purifier weight to put the half-total at $3,4,5$ respectively. The positive hinge $(s-\text{half-total})_+$ has coefficient one at four-sets containing all marks and value two on the full set. Its full-set coefficient is therefore $-3,-2,-1$ respectively. For the last test give $i,j$ weight two, the others one, and the purifier one. The half-total is four. The hinge has coefficient one on each triple containing both marks and on each four-set missing a mark. On four-sets containing both marks the two triple coefficients already account for the full hinge. At the full set the value is three so the full coefficient is $3-3-2=-2$. Pairing the cut with $q$ proves (6).

For completeness consider the fractional maximum of $\sum y_{ij}$ subject to $0\le y_{ij}\le t_{ij}$ and $\sum_{j\ne i}y_{ij}\le u_i$. Its LP dual, eliminating upper-bound prices, minimizes
$$
 \sum_i u_i p_i+\sum_{i<j}t_{ij}(1-p_i-p_j)_+,\qquad 0\le p_i\le1 .
$$
Prices above one can be clipped. There is a minimizer with prices $0,1/2,1$. Choose a vertex of a linearity cell. On the non-boundary prices the tight equations are of the form $p_i+p_j=1$. Each component must contain an odd cycle or an alternating perturbation would preserve the cell locally in both directions. Hence the interior prices equal $1/2$.

Three or more unit prices pay $d$ by (6). For two unit prices $i,j$ and three zeros, the last test in (6) suffices. If there are two units and any interior prices, all three remaining prices are interior by the odd cycle property, and the total bound suffices. With at most one unit, put $Z$ for the zero prices and $H$ for the halves. In twice the objective the edge term is
$2\sum_{ij\subset Z}t_{ij}+\sum_{i\in Z,j\in H}t_{ij}$.
With no unit it is at least $2\sum_{i\in Z}u_i$ by (5). With one unit $a$ it is at least $\sum_{i\in Z}u_i$, since
$\sum_{j\ne i,a} t_{ij}\ge u_i$
by a four-set star with $a$ of weight two, the other three of weight one and purifier weight one. The hinge starts above weight three and selects precisely triples containing $a$ with full coefficient $-1$. Adding the vertex prices proves the desired bound in both cases by (6).

By duality there is a fractional matching of total at least $d$. At an extreme optimum, consider the graph of nonintegral edges. Such edges are strictly inside their bounds. At a tight vertex their incident fractional parts sum to an integer, so a degree-one vertex in this graph is slack. A component with more edges than tight vertices admits a nonzero perturbation preserving all tight degrees, contradicting extremality. A tree is therefore impossible (at least two leaves), and every remaining component is a cycle with all vertices tight. Even cycles allow an alternating perturbation. On an odd cycle the fractional parts must all be $1/2$. Five vertices allow at most one such cycle. Round its edges alternately down and up, starting and ending down, losing just $1/2$ with no degree increase. The total after rounding is at least the integer $d$. Discard any excess units. This proves the local assertion even for isolated five-sets with zero capacities.

## 5. Shared four-sets

By (6) a positive five-set has at least three positive four-faces. Suppose two distinct positive five-sets contain a common positive four-face $U$. Each has at least two other positive faces, each meeting $U$ along a different triple. The lists of these triples on the two sides are disjoint by the triple degree hypothesis. Thus both lists have length exactly two, there are exactly three positive faces per five-set, and no third positive five-set can share $U$. In any nontrivial component each five-set therefore has exactly three active indices $i$ with $u_i>0$. Each satisfies $u_i\ge d$ by (6).

We use one additional five-region fact:
$$
 t_{ij}\ge d \qquad\text{for every two active indices when exactly three are active}. \tag{7}
$$
Here is a finite derivation from [Hernández Cuenca, The Holographic Entropy Cone for Five Regions, Table 1](https://arxiv.org/abs/1903.09148). Delete every outside label by setting it to one. The restricted inequality is valid, so is a **real nonnegative** combination of the listed facet orbits by duality. Its pairing with every single terminal edge is zero by superbalance. Each member of the subadditivity orbit pairs strictly positively with some such edge, hence cannot occur. The remaining seven orbits have nonnegative upper sums. In particular every contributing row must vanish on the same two inactive faces. For reproducibility the small orbit check is as follows, with exact data transcribed in [check.py](check.py).

| Table 1 orbit | Distinct rows | Possible data for positive top and exactly three active indices, sorted within each line |
|---|---:|---|
| 2 | 20 | $d=1,\ u=(0,0,1,1,1),\ (t_{ij})_{i,j\text{ active},i<j}=(1,1,1)$ |
| 3, 4, 5, 6, 7, 8 | 45, 72, 10, 60, 60, 90 | none |

For each representative apply each of the $6!$ permutations to the five physical positions and the purifier. Complement any image containing the purifier, aggregate coefficients and compute minus the sum over supersets for the 1, 5 and 10 coordinates. The three-active test suffices because rows with fewer active indices have zero top by (6). Rows with zero top can only increase the left side of (7). Summation proves (7). This use of real combinations proves a linear bound. No integrality of a facet expansion is presumed.

Necessity of the stated network test follows immediately from the two distinct endpoints of each double. Conversely use integer max-flow. At a five-set let $m_i$ be the amount sent to active face $i$. The three amounts sum to $2d$ and are at most $d$ each. For active $i,j,k$ assign $d-m_k$ copies to edge $ij$. These are nonnegative integers with the correct degrees, and fit by (7). As noted in §3 their triple capacities are disjoint across five-sets. The network respects all shared four-faces. Together with §4 for the isolated five-sets and §3 for the remaining levels this proves the equivalence.

For a tree orient its edges away from a root. For a unicyclic component orient its cycle cyclically and all branches outwards. Each vertex then loses at most one face if it gives up the shared face on the incoming edge. Use any two of its remaining active faces to full amount $d$. No shared face is charged twice. This gives the automatic conclusion.

## 6. Boundaries of the results

The five-set network actually identifies the obstruction in its range. A failed maximum flow supplies a cut of capacity below total demand. Equivalently, for some subfamily $\mathcal A$ in a nontrivial component,
$$
 \sum_U\min\left(u_U,\sum_{V\in\mathcal A:\,U\subset V}d_V\right)
 <2\sum_{V\in\mathcal A}d_V .
$$
Minimize over the positions of the four-set nodes to see this. Producing arbitrary integers that fail this test would not settle PC-90326. They would still need to arise from a valid primitive facet. We do not know whether such failure is possible on valid inputs.

For the elimination test, take the familiar MMI grouping with three disjoint main blocks of size two each, using all six physical labels. Every link contains a complete bipartite graph on the two other blocks. No vertex can start the basic deletion test. Conditioning on the other member of its own block leaves a slice with that same obstruction. The top moment is of order six. The expression nevertheless has an integral tripartite form by the chain rule. Thus stopping is inconclusive even on a familiar valid expression. In the other direction, four-star tests alone cannot support the step from one local matching to many if a triple has a third positive four-superset. Its capacity could then be spent on two faces without decreasing demand at the third. Those two limitations are why the results here are partial.
