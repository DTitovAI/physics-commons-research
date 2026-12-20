# Type-I fusion with arbitrary recycling: computable optimum, cycle costs and a pivot construction

Denis Titov · Independent researcher · [PC-90501](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90501)

## 1. Results and scope

All costs count **supplied photons**. We use the exact ideal graph rules of [proposal 3709](https://github.com/OpenRSI-Foundation/physics-commons/issues/3709), including independent fair outcomes even on inputs in the same component. Write $G_L=P_L\square P_L$.

* For the finite question, Section 2 specifies the optimum as an effectively convergent sequence of rational lower bounds and finite policies. After $j$ blocks the width is at most $3457/(2^j-1)$. We also prove attainment without a memory restriction. This answers the convergent-policy formulation in the proposal. The recursion is very expensive. We do not know a short closed form for the value.
* The following **direct** bounds do not require running that large recursion:
$$
\frac{18370}{59}\ \le E^*(G_4)\ \le
\frac{132435860364328960000}{48628106258723671}
\quad(311.3559\ldots,\ 2723.4426\ldots).
$$
* For the second question,
$$
\liminf_{L\to\infty} E^*(G_L)/L^2\ \ge\ \frac{20472}{767}=26.6910\ldots .
$$
No matching leading construction is proved. This is a partial result for the combined problem.

## 2. A computable real with matching policies

Here is a finite algorithm for **each** term of the answer. Let $U=3457$ from Section 6, which a policy may achieve or beat from any live state by discarding everything. A state $H$ is a finite live graph. Compute its finite closure under local complementations, deletions and permutations, retaining one shortest word to each graph. If the target occurs in the closure, use that word and finish. Otherwise take one of the following actions, after any such word leading to $K$:

1. adjoin a fresh Bell pair, obtaining $K+B$ at cost two,
2. fuse a pair of distinct vertices of $K$, with successors $K_+,K_-$ as in the question and no immediate photon cost.

Each action stores the word and the chosen operation, so execution uses the original graph rules. Fusions strictly reduce the live count. The success rule replaces the surviving vertex's neighborhood by the symmetric difference, excluding both inputs. Failure deletes both. In comparing with arbitrary policies, redundant free moves, including history-dependent ones, cannot do better than choosing among these finitely many alternatives at a decision. An infinite tail of free moves without finishing would violate almost sure termination.

Set $V_0(H)=0$ with forced abort, even at a target. For $b\ge1$ set $V_b=0$ on free completion and otherwise take the minimum
$$
V_b(H)=\min_{K,u,v}\left\{2+V_{b-1}(K+B),\
\tfrac12[V_b(K_+)+V_b(K_-)]\right\},
\tag{1}
$$
omitting invalid fusions. Resolve ties by any fixed enumeration, e.g. lexicographic graph, word, action and vertex indices. Calculate an abort probability $f_b(H)$ on this same minimizing graph: one at budget zero, zero at free completion, the successor probability on a purchase and the arithmetic mean on a fusion. No probability is optimized separately.

These rules define a finite transition graph from $(b,\emptyset)$. The pair (remaining purchases, live count) decreases lexicographically, with at most $2b$ photons live. The graph charges through purchase $b$ and aborts immediately then, if reached. Thus $L_b=V_b(\emptyset)$ is a rational lower bound on the true infimum, by truncating any admissible policy. Truncated costs are monotone in $b$, and $V_b(H)\le U$ everywhere by the discard policy. Each minimizing suffix satisfies this same bound.

Use $b=jU$, $j=1,2,\ldots$. Reaching the next $U$ purchases costs at least $2U$ photons from the present decision. Conditional on any reached block boundary with at least $U$ purchases left, this has probability at most $1/2$ by the suffix bound. Consequently $f_b(\emptyset)\le2^{-j}$. Replace each abort by deletion of all live vertices and return to $(b,\emptyset)$. This gives a finite policy, halting almost surely, with exact expectation
$$
A_b=\frac{L_b}{1-f_b(\emptyset)},\qquad
0\le A_b-L_b\le\frac{U}{2^j-1}.
\tag{2}
$$
In particular $E^*(G_4)=\lim_{j\to\infty} L_{jU}=\lim_{j\to\infty} A_{jU}$. The graph prescription includes both transitions and terminal words. Deterministic operations between fusions can be combined into a single list as in the supplied checker. There is no deterministic abort loop from empty because its probability would be one. Equations (1)–(2) give a precision-dependent finite size and an error certificate independent of an unknown optimal strategy. No enumeration of an infinite policy space is required.

One can also realize the infimum exactly in the unrestricted model. Take $V=\lim_b V_b$ pointwise. Finitely many actions at each state permit passing the limit through the minimum. Choose minimizing actions in the resulting stationary equation, finishing on the free closure of the target. Telescoping at any finite action horizon gives expected paid cost up to that horizon at most $V(\emptyset)$, since the residual value is nonnegative. Infinitely many actions would require infinitely many purchases. Monotone convergence thus gives almost sure termination and cost at most $V(\emptyset)$, necessarily equality. This last selector need not be effectively extracted by exact comparison of real numbers. The finite policies in (2) avoid that issue.

## 3. Paying for cycles as well as size

For a graph state $H$ let $k(H)$ be the least total cycle rank of any tensor network representing its nonzero pure tensor up to scalar. Allow complex tensors of valency at most three, binary bonds and one free binary leg for each output. View free legs as edges to labeled leaves. Allow disconnected networks, counting $|E|-|V|+$ number of components. This minimum exists by binary splitting of graph-state copy tensors and using two-index phase tensors for graph edges. The empty tensor has cost zero.

Local Cliffords and single-qubit projections cannot increase $k$: absorb the maps on the legs. Vertex deletion can be realized by projecting onto zero, and local complementation by local Cliffords. Tensoring two networks and successfully fusing one leg from each joins their components by a trivalent tensor at no cycle cost. Joining two legs within one network adds at most one cycle. Indeed the success map identifies two binary indices, retaining one. In graph-state amplitudes the two incident linear phases add modulo two, and an edge between the inputs induces only a local sign. Failure is projection on separate legs. These arguments use conditional tensors and do not change the probabilities stipulated by the problem.

For any output subset $A$ the base-two log Schmidt rank is
$$
\rho(A)=\operatorname{rank}_{\mathbb F_2}\Gamma_{A,A^c}.
$$
Indeed after removing phases inside the sides, distinct binary row combinations give orthogonal characters. A network cut exposing $h$ bonds gives Schmidt rank at most $2^h$ by expanding over their indices. Also $k=0$ for all graph states of size at most four. For four, some two-versus-two cut has $\rho\le1$: the three binary determinants sum to zero since each matching product occurs twice. Factor the corresponding flattening of rank at most two. Smaller sizes need at most one tensor.

Maintain a partition into **historical blocks**, each carrying a pure graph state. A Bell pair starts its own block. A successful cross-block fusion unites the blocks. Failures, internal fusions and deletions retain the partition on survivors, even if a block now factors. Local operations and relabeling preserve this ledger. This avoids relying on additivity of minimum network complexity after a split.

In units of $1/59$ photon charge a block with $a$ outputs
$$
w(a)+2134\,k(H),\quad
w(0{:}9)=(0,0,118,472,1026,1652,2406,3096,3818,4556),
$$
with slope $754$ from nine onward. The following integer inequalities suffice:
$$
\begin{aligned}
w(a-1)&\le w(a) && (a\ge1),\\
w(a+b-1)+w(a-1)+w(b-1)&\le 2w(a)+2w(b) && (a,b\ge1),\\
w(a-1)+w(a-2)+2134&\le2w(a) && (a\ge6).
\end{aligned}
$$
Direct substitution through 11 checks all of them ([integer replay](check.py)). Raising either variable from 11 onward leaves the corresponding differences fixed by affinity. The first controls deletion, the second cross-block fusion. The third pays for the possible internal cycle. For $2\le a\le5$ both successors have complexity zero. The Bell charge is exactly two photons. Thus expected total charge never grows by more than expected payment. Freeze at completion, use first a finite action horizon and then Fatou's lemma. A connected graph state cannot factor across a nonempty bipartition, so all target legs belong to a single block. Extra legs may be deleted. We have proved
$$
59 E^*(G)\ge w(|G|)+2134\,k(G)
\tag{3}
$$
for every connected target with the prescribed operations.

## 4. Grid constraints on a network

Take a minimum-rank network, dropping scalar factors, suppressing valency two and absorbing unlabelled ends. It is connected by entanglement of the target. The grids considered have no two-against-rest cut of rank one. For $4\times4$ see below. For $L\ge5$ two vertices each have an external neighbor, and cannot have identical external neighborhoods. Adjacent vertices have disjoint external neighborhoods by bipartiteness. Nonadjacent vertices have at most two common neighbors and equality of the neighborhoods would require two degree-two corners sharing neighbors.

For the network argument it suffices to exclude dangling **trees** with multiple leaves by this fact (they have a cherry). To rule out more general bridges, observe that in any connected graph a rank-one cut consists of a complete bipartite crossing. If one active side has size one this is a vertex separator unless its entire side is a singleton. The grid stays connected after deleting one vertex. If both active sides have size at least two the crossing is exactly a square $K_{2,2}$, by the common-neighbor bound. This would place opposite square corners together and adjacent corners apart. At least one square edge has a second elementary square incident to it. The three-edge detour round that square avoids the crossing, a contradiction. Thus a bridge can isolate at most one output on its smaller side. Absorb any such subnetwork into a scalar or a single leg map. This preserves the represented tensor without adding cycles.

After these reductions there are no bridges between internal vertices. Each output attaches at a vertex with two internal edges. Suppressing those vertices in the internal graph yields a cubic multigraph of junctions, with an ordered chain of outputs along each edge. A pure cycle is excluded separately below. A tree would give a cherry. For $k=k(G)$ the cubic kernel has $v=2k-2$ junctions and $3k-3$ chains by degree counting. No loop is possible since the third edge would be a bridge. Parallel edges are allowed.

**Four by four.** The minimum $\rho$ at subset sizes one through eight is $(1,2,2,3,3,3,4,4)$. This is exhaustive binary row reduction on the indicated subsets, with complete code in [check.py](check.py). It excludes a cycle by four consecutive outputs. The three chains at a junction have at most six outputs in total: otherwise take prefixes totaling seven, with their common junction. The cut exposes at most three bonds, contradicting rank at least four. Counting each output twice gives $32\le6(2k-2)$, so $k\ge4$. Substitution in (3) proves the lower endpoint.

**Large squares.** Denote the output count by $N=L^2$ and the outer rim size by $b=4L-4$. Call sites off the rim interior. A set of at most four interior sites has full row rank. Indeed for any nonempty support $D$ of a dependence, its outside odd neighbors must all belong to the set. There are at least four such neighbors, one just beyond each extreme side of its bounding rectangle, each with a unique neighbor in $D$. It follows also that a dependent interior set of five must be a cross, a single center and its four neighbors. Its rank is exactly four. Two different crosses share at most two sites.

Any three consecutive interior outputs on a chain would have a two-bond cut and are impossible. The same observation rules out a pure cycle for $N>3b$. A chain with $j\ge1$ rim outputs carries at most $j+2(j+1)\le5j$ outputs. Call such chains dirty for this count and omit their loads, losing at most $5b$ outputs. Every other chain has length at most two, with length meaning number of outputs. A junction is good if all incident chains are clean. At most $R\le2b$ junctions are exceptional. Let $s_v$ be the sum of incident clean lengths. At a good junction $s_v\le3$ by the four-site result applied to prefixes. At the others $s_v\le6$.

We give the additional incidence constraint used to strengthen this estimate. Call a good junction full if $s_v=3$. For each full $v$ having only good neighbors,
$$
\sum_{w\sim v}(3-s_w)\ \ge\ 2.
\tag{4}
$$
Here are details addressing possible multiple edges.

* A full junction cannot share parallel chains with a good neighbor. Include both junctions, the parallel chains and all their other incident chains up to the next junctions. This encloses at least three interior outputs with at most two exposed bonds. If there are three or four outputs the rank contradiction is immediate. For five the rank is at least four. There can be at most five as the neighbor has at most one further chain of length at most two. In the triple-parallel case there are only the two junctions and at most three outputs under the full-load assumption.
* For a single common chain of length $t$ the two junctions together with all their incident outputs have $3+s_w-t$ sites and a cut of size at most four. Six is impossible: it requires $t=0$, with both junctions full. Omitting the last output of any positive outward arm still gives a four-bond cut. Two such omissions give different dependent five-sets with four sites in common. Five sites force a cross containing the three outputs incident to $v$.
* At most one neighbor can give five sites. Two forced crosses containing the same triple would have to coincide. Their two remaining outputs would lie on chains between those two neighbors, since they are incident to both but not to $v$. The three junctions therefore form a triangle. Including all their incident chains up to the next junctions encloses exactly this cross with at most three exposed bonds. Its rank is four.
* The three lengths at $v$ sum to three. Summing $3+s_w-t$ over its neighbors yields $6+\sum s_w$, at most $5+4+4=13$. This proves (4).

Write $V=2k-2$ and $D=\sum_{\rm good}(3-s_v)$. There are at least $V-R-D$ full junctions and at most $3R$ have an exceptional neighbor. Since each deficit can be used at most three times, $2(V-4R-D)\le3D$. Therefore
$$
2(N-5b)\le 3(V-R)-D+6R\le(13V+23R)/5.
$$
In particular $k\ge1+(5N-48b)/13$ for sufficiently large $L$. Equation (3) gives the claimed lower density $(754+2134\cdot5/13)/59$.

## 5. A quadrant with two recycling counters

We use the star notation and row geometry of [Qian et al., issue 4398](https://github.com/OpenRSI-Foundation/physics-commons/issues/4398). The local square construction is different. Instead of waiting for two independent bridges between the same centers and risking a fresh star center, form a temporary tree and pivot it. This returns the innermost star's extended arm to a leaf on a failed join.

A star with $m$ leaves is denoted $S_m$. Build $S_1$ by buying a Bell pair. Fuse centers with local restart on failure, splitting $2=1+1$, $4=2+2$, $6=4+2$, $8=4+4$. On failure remove the isolated leaves of just these stars. The respective costs for $m=1,2,4,6,8$ are $2,8,32,80,128$ since the mean is twice the sum of the two subcosts. To recharge a held $S_4$ to $S_6$ or a held $S_6$ to $S_8$ fuse with a fresh $S_2$, using a fresh target star after failure. The means are $8+80/2=48$ and $8+128/2=72$.

Use row-major labels starting at zero. In each quadrant the roles $(a,b,c,d)$ are as follows:
~~~text
 (1,4,0,5)     (2,7,3,6)
 (13,8,12,9)   (14,11,15,10)
~~~
Prepare $S_6$ at each of $a,b$ and $S_8$ at $d$.

1. Fuse one leaf each of $a,b$. Failure consumes these leaves only. Success gives a bridge $r$ with neighbors $a,b$.
2. If a bridge was made, extend one leaf of $d$ by fusing it with one endpoint of a fresh Bell pair. On failure delete the isolated partner, recharge $d$ from six leaves if necessary, and repeat this step while holding $r$. On success the arm is $d-c-z$.
3. Fuse $r,z$ retaining $r$. Failure deletes $r,z$, returning $c$ to the ordinary leaves of $d$. Success gives the tree edges $ar,br,rc,cd$ in addition to the untouched leaves. Locally complement at $r,c,r$ in order, then delete $r$. Indeed the first move adds $ab,ac,bc$, the second toggles the edges within $\{a,b,r,d\}$, and the last center has just $d$ as neighbor. The result has the square edges $ac,bc,ad,bd$. Stop the quadrant.
4. After any unsuccessful outer trial (step 1 failure or step 3 failure), recharge both $a,b$ from four leaves if necessary and start again at step 1. Never replenish unused resources speculatively.

Outer failures before completion have geometric tail $(3/4)^j$ because each outer trial finishes with probability $1/4$. Every two failures require recharging both outer stars, giving $9/7$ expected paired recharges. Counting only extension attempts, each one has probabilities $1/2$ for a leaf loss, $1/4$ for a join failure returning the leaf, $1/4$ for completion. Eventual supply of a bridge costs a finite mean and uses independent trials. Ignoring returns, the tail for at least $j$ losses is $(2/3)^j$, hence the expected number of six-to-eight recharges is $4/5$. The mean number of Bell extensions is four. By summing the conditional expected costs of each invoked subroutine the total quadrant mean is
$$
C=160+96(9/7)+128+8+72(4/5)=16696/35.
$$

The final outer leaf count $x$ on **each** of $a,b$ and the count $y$ at $d$ are correlated. To compute their law, let $i,j\in\{0,1\}$ be the parities of outer failures and inner leaf losses just before step 1. A bridge failure flips $i$ only, with mass $1/2$. Conditional on making the bridge, the terminal inner parity at the next join is $k$ with probability $T_{jk}=(1+1_{j=k})/3$, by summing the geometric law of failed extensions. Thus mass $T_{jk}/4$ goes to $(1-i,k)$ and mass $T_{jk}/4$ exits with $(x,y)=(5-i,7-k)$. Starting at $(0,0)$ the four expected visit counts in binary order are $(1264,256,864,276)/665$. Substituting in the exit law gives
$$
D(5,7),D(5,6),D(4,7),D(4,6)=(232,148,167,118)/665.
$$

## 6. Two assembly policies

To make a seam edge, try a leaf pair on the two specified centers until the first success or exhaustion of the allowance. On success locally complement the new bridge and delete it, adding exactly that edge. These centers were nonadjacent. Each try costs no new photons. Write $p_j=1-2^{-j}$. Build a row from two independent quadrants, connecting the two $a$ centers and the two $d$ centers, restarting only that row on failure. Store a finished first row during preparation of the second. Connect rows along $(4,8),(5,9),(6,10),(7,11)$, discarding both rows on any vertical exhaustion. On completion delete all spare leaves. The four squares supply sixteen grid edges and the seams the remaining eight.

**Fixed reserves.** Trim $x$ to four and $y$ to six after each quadrant. Allow four attempts for each outer seam and three for each inner one. Delete unused leaves allocated to a completed seam. Each row succeeds with probability $p_4p_3$, and vertical assembly with $(p_4p_3)^2$. This yields
$$
4C/(p_4p_3)^3=140056199168/40516875<3457.
$$
[policy.py](policy.py) generates the exact 332-state transition graph used to check this bound, including the ordering of all operations and the output permutation.

**Flexible reserves.** Retain both counts. With quadrant types $(x,y),(u,v)$, try the horizontal outer edge up to $\min(x,u)$ times. On success discard unused $a$ leaves and try the inner edge up to four times. If this succeeds at attempt $t\le4$, the two vertical port pairs have reserves $(x,y-t),(u,v-t)$. Each pair consists of the outer and inner count on one side. Record these two pairs in lexicographic order, which may be realized by a horizontal reflection of the row. Add mass
$$
D(x,y)D(u,v)p_{\min(x,u)}2^{-t}
$$
to this row type in a table $W$. Thus $R=\sum W=11145/12544$. Make two rows independently with conditional law $W/R$. For each pair of rows, compare the two relative reflections. For an alignment write $P$ for the product over the four corresponding vertical ports of $p_{\min(m,m')}$ using their available counts. Choose the larger product, with either orientation on ties. Reflection preserves the row edges and each of the four vertical connections has private leaves. Therefore
$$
S=\sum_{A,B}\frac{W(A)W(B)}{R^2}\max\{P(A,B),P(A,\operatorname{rev} B)\}
=\frac{340396743811065697}{431661466374000000}.
$$
Here reversal swaps the two port pairs. The row mean is $2C/R$, and the final mean is $4C/(RS)$, giving the upper endpoint in Section 1. This uses linearity and a fresh continuation after a failed trial, with no assumption that trial cost and success are independent. All loops have positive renewal probabilities and finite means. Counts and call depth are bounded. The finite state graph is given by the subroutine rules above with the current graph, counters, program position and return stack as the state. [check.py](check.py) replays the rational law over 31 row types. The explicit 332-state replay pertains only to the fixed reserves.

See [review.md](review.md) for attribution, limitations and attempted falsifications.
