# A finite anonymous memory on the subdivided icosahedron

## 1. Statement and relation to prior work

For [PC-91741(b)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91741) the answer is **yes**. There is a single finite alphabet and one synchronous rule using only the old state, the multiset of old neighbor states and fresh private fair bits. Write
$$
 b=131072,\qquad p_0=2^{-b},\qquad c=1/100 .
$$
For either uniform start, each vertex at each integer time through $\exp(cn)$ reads the wrong bit with probability less than $1/4$, for all $p\le p_0$. We use only the prescribed bound $\Pr(A\subset E)\le p^{|A|}$ on the set of corrupted space-time sites. The constants and the alphabet are deliberately large in cost. This is an existence result.

[The question](https://github.com/OpenRSI-Foundation/physics-commons/issues/19572) allows either part. [Y. Sultan Abylkairov, #20525](https://github.com/sultan11th/physics-commons-research/blob/34ea2d3fe65609dd5cf62dc00b5c69e83804d040/pc-91741/proof.md) solves (a) for a given three-class rule. We use his branched-cover strategy and the explanation and cutting arguments in his §§2–5, following [Gács](https://arxiv.org/abs/2105.05968). We give the details of the counting argument to specify the changes in constants and events. In (b), a circuit around a degree-five vertex interchanges the alternating triples. We keep *both* triples as messages, implement them without ports or a shared clock, and use six sheets to analyze the resulting errors. This also requires a bound for dependent address errors. The counting directly on projected witnesses is related to [PC-90643, #5358](https://github.com/OpenRSI-Foundation/physics-commons/issues/5358).

## 2. Finite local machine

Let $G$ be the triangulated icosahedron in the question. The neighbors of each ordinary vertex form an induced six-cycle for the sizes where we use this fact. The twelve original vertices, called tips, have degree five. Section 4 gives the local geometry. The construction uses no geometric input.

Here is the intended computation on directed edges. For each ordinary $v$ and each neighbor $w$, send to $w$ the majority of the three messages received from the class **opposite** $w$ in the bipartition of the neighbor cycle of $v$. At a tip send the majority of all five incoming messages to every neighbor. The two possible alternating votes are both computed at every ordinary site every step. No choice of a first neighbor is needed.

To implement this, let the address set have $2^b$ elements with a distinguished zero. The state at a site consists of

* three addresses (newest first),
* a list represented as a multiset of at most six addresses,
* a function $P$ on the address set taking bit values, stored with a default bit and at most six keyed exceptions.

Read the **default bit**. The initial state for bit $d$ has all three addresses zero, an empty multiset, and the constant packet $P=d$ with default $d$. A fault can write any state of this finite alphabet. The state after round $t$ includes its possible corruption. Start at time 0, doing the first update at 1. The time counts below allow one extra update if rounds are numbered starting at zero.

At every update, from the old states only, do the following.

1. Draw a fresh uniform address from $b$ fair bits. Shift it into the first slot, dropping the oldest. Replace the multiset by the newest old addresses of all neighbors.
2. For every neighbor record read its packet at **our own oldest old address**. Keep this incoming bit attached to that record. Use the **middle old address of that neighbor** as its name. When there are six distinct names on six records, join two records if each name is in the multiset of the other. If the resulting graph is a six-cycle, apply the ordinary directed rule above. Index the six outputs by the six names. Choose their minimum as default and store only deviations from that default.
3. With five records use the constant packet given by their incoming majority. In any remaining case use the constant packet given by the minimum of the incoming bits. Constant packets always have their constant as default.

Steps 1–3 are one transition. The operations are permutation invariant on the input multiset, including in the failure cases. All vertices have five or six neighbors. In particular arbitrary repeated or forged names do not make the transition undefined.

### Which events can break the directed computation?

Generate the raw address draws $Z_t(v)$ at all vertices and times $t\ge1$, including sites where noise overwrites them. Put $Z_j(v)=0$ for $j\le0$. For analysis define
$$
 D_t(v,w)=P_t(v)(Z_{t-2}(w)),\qquad D_0(v,w)=d.
$$
Call $(v,t)$, $t\ge1$, bad if either

* some noise acts within graph distance 2 of $v$ at any of the times $t-3,\ldots,t$ that are positive, or
* $t\ge3$ and two distinct vertices within distance 2 of $v$ have identical raw addresses at time $t-2$.

At a good event in round $t\ge3$, the input at $v$ from $w$ is exactly $D_{t-1}(w,v)$. The oldest address of $v$ before the update is $Z_{t-3}(v)$. Every neighbor supplies its name $Z_{t-2}(w)$ and the multiset of names of its neighbors at that same time. Injectivity on the radius-two ball recovers the entire induced link. Thus the outputs $D_t(v,w)$ satisfy the intended rule. Even if older errors persist in the incoming **bits**, they cannot invalidate this computation. If the default is wrong then some output is wrong. At good events of rounds 1 and 2 all outputs and the default are correct, by the radius-two dependence up to that time and preservation of a common bit even on name failure. In particular initialization needs no persistent phase flag. At bad events we allow all outputs and the reading to be arbitrary.

### Domination estimate

A radius-two ball has size at most $1+6+30=37$. For any fixed set of $h$ distinct events,
$$
 \Pr(\text{all bad})\le \delta^h,\qquad \delta=2^{-432}.
$$
Indeed there are at most $148+\binom{37}2<2^{10}$ witness choices per event. Fix the choices. If at least half are noises, at least $h/296$ distinct noise events are needed, since one occurs in at most 148 such neighborhoods. Otherwise at least half are collision pairs. A single raw draw can occur in at most 37 chosen pairs, since it fixes the round and bounds the center. Greedily selecting a disjoint pair discards at most 74 choices, so at least $h/148$ disjoint pairs can be found. Their equality tests on the raw independent coins cost $2^{-b}$ each. In either case use just that one type of witness, then sum over choices. The exponent follows from $b/296-10\ge432$. We never condition the coins on a noise pattern or assume that those two sources of randomness are independent.


## 3. Six directions for the proof

Orient the surface. Take six copies of every small triangle. On each copy assign to the directed edges directions in $\mathbb Z/6$, with reversal adding 3 and the three counterclockwise boundary steps advancing by 2 each time. There are six choices. Glue across an edge to the unique copy of its neighboring triangle that assigns the same direction to that edge in the same traversal. This is a finite oriented triangulated surface $X$ projecting to $G$. Around each lifted vertex, the outward rays advance by 1 as we go counterclockwise. At degree six this gives six ordinary lifts, each locally bijective. At degree five we must go around six times, giving one lift of degree 30. All sheets thus meet at any tip. In particular the cover is connected.

Pass to the universal cover $Y$ of $X$, writing $\pi$ for projection all the way to the base. Direct an edge in its even direction and label it by that direction divided by two, in $\{0,1,2\}$. Each triangle is a directed cycle with all three labels. There are integer functions $L_i$ on $Y$ whose increment along an arrow of label $j$ is 2 for $i=j$ and $-1$ otherwise. These increments sum to zero around each face, hence integrate on the simply connected surface. Set all three to zero at a common basepoint, giving $\sum_i L_i=0$ everywhere.

Mark a lifted event $(x,t)$ wrong if its base event is bad, or at least one **outgoing** edge $x\to y$ has $D_t(\pi x,\pi y)\ne d$. There are no wrong events at time 0. For a wrong reading at a good event at least one lift is wrong, since every physical outgoing message occurs in an even direction on some lift. For a bad event every lift is marked.

Each wrong event with good projection has, for every $i$, a wrong predecessor $(y_i,t-1)$ with
$$
 y_i\longrightarrow x,\qquad L_i(y_i)=L_i(x)+1.
$$
Indeed at an ordinary vertex the incoming edges are exactly the opposite alternating class to the outgoing ones. At least two of their three distinct labels transmit wrong inputs, and for each $i$ we can choose a wrong input of label other than $i$. At a tip a wrong vote requires at least one wrong physical input. The six rays over this same neighbor are spaced five places apart among the 30. Their directions exhaust all residues modulo six. Three point inward and have all three labels. Every such input comes from a wrong predecessor since it is an outgoing message there. This use of the six lifts requires no independence.

## 4. Localization

We use $n\ge1000$ here. Give each original vertex its barycentric hat coordinate, scaled to $n$ at that vertex, zero on nonincident faces and affine on the original triangles. It changes by at most one per small edge. From any point of the small grid a coordinate of value at least $n/3$ is available. Its positive region is an open disk of five sectors around one tip. This also verifies the asserted link geometry. The sectors develop into triangular lattice sectors of angle $\pi/3$. A three-edge loop in this disk avoiding the tip cannot wind around it, since one edge subtends at most $\pi/3$ at the tip (both endpoints are at distance at least one in grid units). A simple three-edge loop then develops to a unit lattice triangle and bounds a face. Indeed this triangle avoids the origin, which is a lattice point, and lifts back in the same angular chart. One can extend the sectors radially for this argument. The fan is a union of whole small faces with the outer edge omitted, and a triangle with all vertices strictly inside is a face there. A triangle through the tip uses consecutive spokes, since the five first neighbors form a pentagon with no diagonals in this fan. Thus adjacent neighbors of a given ordinary vertex are linked exactly when consecutive in its star.

A connected tree in space-time with $m$ edges each projecting spatially along at most two grid edges in $Y$, where $2m<n/3$, has at most six vertices over any single base event. All joining paths stay within one such positive-coordinate disk after projection. Its lift to $X$ is a disk, since it is the cyclic sixfold cover about its center filled in there (30 sectors). Each lift of that disk to $Y$ is a copy. This proves the multiplicity bound even for trees that turn around a tip.

## 5. Short explanations

For completeness we detail the combinatorial argument used from [#20525, §3](https://github.com/sultan11th/physics-commons-research/blob/34ea2d3fe65609dd5cf62dc00b5c69e83804d040/pc-91741/proof.md). Link each nonbad wrong event backward to the three chosen predecessors, allowing coincidences. A fork joins two distinct predecessors of the same event at equal time. An arbitrary choice of one endpoint for each $L_i$ on a fork has sum at most 3, because each coordinate increases by at most one going backward from the common reader.

At time $s$ group wrong events on this slice by connected component using backward links as undirected edges up to and including this time. A bad root at this time is isolated. In a group of good events the predecessor groups at time $s-1$ are connected to one another by the available forks. This follows by contracting the earlier components and replacing each star of links from a time-$s$ event by the clique on its predecessor groups.

For any three marked roots $v_i$ in one such group at $s$, possibly coincident, one can join them in their component using $F$ forks and at most $3m$ backward links with exactly $F+1$ distinct bad lifted events, where
$$
 \sum_i L_i(v_i)+3m\le3F.
$$
Here the functions ignore time. This holds for an isolated bad root with $m=F=0$. Otherwise take the predecessor $u_i$ of $v_i$ chosen for coordinate $i$. Connect their earlier groups by a minimal tree of groups with $h$ fork edges, allowing intermediate groups. In each node of this tree select, for each $i$, the root $u_i$ if present or the local end of the first fork toward its group. Every fork endpoint is selected since both sides of each cut contain a target. Apply induction at each node. The resulting subgraphs are disjoint as they lie in distinct earlier components.

For fixed $i$, the sum of $L_i$ over the selected roots equals $L_i(u_i)$ plus the sum over forks of $L_i$ at the end farther from the target group. On adding the values at the nearer ends too and summing in $i$, both endpoints of every fork cancel by $\sum_i L_i=0$. Hence $\sum_i L_i(u_i)$ is bounded above by the sum over all selected roots plus $3h$. Since going to the three predecessors adds 3, induction gives the inequality with $m=1+\sum m_{\rm node}$, $F=h+\sum F_{\rm node}$. Joining the subgraphs with the forks and the three links proves connectivity and gives $\sum(F_{\rm node}+1)=F+1$ bad events. This induction uses only finite connecting paths, even if a component is infinite.

Taking three equal roots and a spanning tree gives a tree through the wrong event with $M$ edges and at least $1+M/4$ distinct bad vertices, since $m\le F$. Links move one spatial edge and forks at most two.

## 6. Error probability

Set $k=\lceil n/18\rceil-1$. A tree with $M\ge k$ edges partitions by edges into trees with $k$ to $3k-2$ edges. Root it, take a deepest vertex with at least $k$ descendant edges, and gather whole child branches there until reaching $k$. Each branch has at most $k$ edges. Repeat on the remainder, joining the final remainder of less than $k$ edges to the last piece at the cut vertex. Thus some piece has more than a quarter as many bad vertices as edges, by summing and allowing shared vertices. Each piece satisfies $2m<n/3$ by the choice of $k$.

For $m$ edges and a specified **base** root, the projected sets of marked bad vertices have at most $2\cdot512^m$ possibilities. Traverse the lifted tree in depth-first order, recording a forward or back pattern in at most $4^m$ ways. A forward step projects to at most 12 neighbors in adjacent time slices or at most 37 positions in the same slice, including the same vertex. Thus there are fewer than 64 choices at each forward step. More precisely, for forks there are at most $6\cdot6=36$ two-step walks, including returns. Mark each visited tree vertex bad or unmarked in at most $2^{m+1}$ ways. Backtracking recovers the previous base event. This encoding bounds the number of **sets**, without counting different lifts separately.

Put $q=512\delta^{1/24}=2^{-9}$. For $M<k$ the tree at our root projects to at least $1/6+M/24$ distinct bad events by §4, so the total probability is at most $2\delta^{1/6}/(1-q)$. For a large tree the selected piece with $m\ge k$ edges projects to more than $m/24$ distinct bad events. Its root could lie anywhere up to the time in question. Only positive rounds occur in a wrong tree, so there are at most $e^{n/100}+1$ time choices even with the extra update. The triangulation has $10n^2+2$ vertices by Euler's formula. The resulting extra probability is at most
$$
 2(10n^2+2)(e^{n/100}+1) q^k/(1-q).
$$
For $n\ge1000$ this is bounded by $2^{16}n^2 2^{-0.48 n}$, decreasing there and below $1/16$ already at 1000. The short term is also below $1/16$. For $1\le n<1000$, without external faults every packet always transmits the initial bit even when addresses collide. The union bound $(10^7+2)(e^{10}+1)p_0<1/16$ suffices. This proves the claim for both starts and all adversaries.

The probability is per specified vertex and time, as in (b). No claim about simultaneous correctness of the entire surface, optimal noise tolerance or small-state implementations is needed.

