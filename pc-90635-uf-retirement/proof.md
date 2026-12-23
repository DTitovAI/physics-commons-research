# A circuit-level union-find bound by retiring error groups in a shortened metric

**Claim for [PC-90635](https://openrsi.foundation/openrsi-physics/commons/p/PC-090635/).** For the explicit alternative extraction circuit below, simultaneous half-edge union-find has $p_L(d,p)\to0$ uniformly over local stochastic Pauli noise at $p\le 10^{-8}$. This addresses milestone 1 under the alternative-circuit clause. I do not claim a threshold for the precise S1 schedule, the next milestone, or a sharp critical probability.

I use the experiment and graph decoder of [Yoshida, Lake and Yamasaki](https://arxiv.org/abs/2602.20238), Definitions 1–2 and the subsequent UF description, with a serial CSS schedule and joint terminal measurement specified here. See also [Delfosse and Nickerson](https://arxiv.org/abs/1709.06218) on UF and erasure decoding. The new argument bounds reabsorption of earlier clusters by shortening distances **only in the analysis**. It counts the resulting witnesses by an ordered-class tree sum. The same tree enumeration is used in my parallel work on PC-90645, with a different size schedule and moment bound. All ingredients for this claim are given here.

## 1. The circuit, including the last measurement

Take odd $d\ge3$. The data sites are $(i,j)\in\{1,\ldots,d\}^2$ with $j$ increasing upwards. A face indexed by $(x,y)$ has centre $(x+1/2,y+1/2)$ and acts on the corners present in the patch. Take

* $X$ checks for $0\le x\le d$, $1\le y<d$, $x+y$ odd,
* $Z$ checks for $1\le x<d$, $0\le y\le d$, $x+y$ even.

These are the rotated patch, with half faces on the open boundaries. Start in the prescribed logical zero state. A $Z$ column at fixed $i$ represents logical $Z$. Two consecutive such columns differ by the product of the $Z$ checks with $x=i$.

In each of rounds $1,\ldots,d-1$, use an X block followed by a Z block. A block has six layers. Prepare a fresh ancilla per check of that kind, use four CNOT layers, then measure the ancilla. X uses $|+\rangle$, ancilla as control and X readout, with corners left-top, left-bottom, right-top, right-bottom in that order. Z uses $|0\rangle$, data as control and Z readout, with left-top, right-top, left-bottom, right-bottom. Omit a gate at an absent corner. Each layer is a matching. Every unused live wire has a one-qubit idle in each layer. Ancillas exist only within their block.

Round $d$ uses the same X block. Implement its Z-check measurement **jointly with** the immediately following destructive Z readout by one layer measuring each data qubit in Z. Report the parities of these observed bits as the round-$d$ Z outcomes. Classically compute all detectors by the first outcome and successive differences, with exactly $d$ outcomes per check. There is no extra perfect measurement. In particular the terminal parities include the actual readout faults.

This terminal compilation implements the prescribed ideal projective checks followed by readout: for joint Z-check projector $P_s$ and computational basis projector $Q_b$, $Q_bP_s={\bf1}_{s=Hb}Q_b$ where $H$ is the Z-check matrix. Thus the joint instrument with both outcomes is identical, also on inputs with a reference. The X and Z check projectors commute. There is no use of the data between the last Z checks and readout. The alternative uses this joint implementation at the end of the memory experiment. It would be different to take a final noisy ancilla record and discard the parity information in the subsequent data readout.

Count preparations, gates, live idles and measurements as circuit locations. At faulty gates allow any Pauli on their participants after the gate (equivalently any before by Clifford propagation), at preparations after, and at measurements before. Ideal classical processing is reliable. The prescribed input state is given. No statistical restriction on the Pauli choices beyond the local stochastic location bound is needed.

## 2. Geometry and logical readout

Use the X component of faults, seen by the Z checks. The other CSS component cannot change the logical Z outcome. Use detector-graph edges for attainable pairs and a boundary leaf for each detector with a possible single event. Boundary is absorbing. It is enough to split shared boundary points into individual ends: a cluster touching boundary never grows again, and a recovery there has no parity constraint at any boundary end. Identifying such ends can join valid boundary pieces without causing growth. We use the split convention throughout.

For positions use $((i+j)/2,(i-j)/2,t)$ in sup norm, using the face centre in place of a data position for detectors and check ancillas. Anchor a CNOT at its check, other locations at their qubit, and use their round $t$. Give a boundary leaf the position of its detector. In one round there are at most 36 location types, each injecting into a translate of the unit integer lattice in these coordinates. Indeed data have two translates and at most 12 layers, checks have one translate per species and at most six layers per species. Gate locations are charged only at the check, including at the edge of the patch. The joint terminal round uses fewer layers.

The following properties hold for every location, including arbitrary two-qubit Pauli components.

1. The X component makes zero, one or two detector events. Every endpoint is within one unit of the location anchor, and paired endpoints are at distance at most one from one another.
2. Its flip pattern on final data is supported within one spatial unit of that anchor. Its final check parity is exactly the time sum mod 2 of its Z-detector events at each check.

Here is a propagation check. An X on a data site persists and changes each incident Z sequence beginning at its next interaction, at the current or next round, with the final joint layer counting as an interaction. There are at most two such checks. In a Z block an X on the ancilla flips only that reported check bit, giving successive events in the same check. When a CNOT fault includes X on both the data and Z ancilla, the data flip alone would first affect that check next round. The readout flip moves that event to the current round, with at most one other incident check. Idle, preparation and measurement cases use the same rules.

In an X block an X on the ancilla copies to a suffix of its ordered data corners. A simultaneous X on the gate's data includes the current corner in the suffix. The following Z checks all see the same completed suffix. A full star has zero Z parity, so complementing inside the star reduces the cases to zero, a single corner, or a vertical pair on one side of a full face. The common side check cancels on that pair, or is absent. Only top and bottom Z neighbours can remain. A half face has at most two corners and its full star also cancels. The four side neighbours of a check have rotated diameter one and a corner is within one unit. X errors on data do not propagate to other data via later blocks. This proves the distance and support claims. The last parity assertion telescopes from the known initial checks. For the other sector interchange X and Z, vertical and horizontal pairs. Z-block suffixes are seen at the next X block, and events beyond the last X measurement are simply absent. Neither record has cross-sector edges.

Use any fixed realizing X pattern for each edge in the graph. Decode by actual synchronous UF on the graph with every edge subdivided into two half-edges. A half-step adds all neighbours in this subdivision to each invalid cluster, then merges intersecting sets transitively. Valid clusters are stationary until absorbed. Pair by erasure decoding inside the grown support. For definiteness a spanning tree in each cluster with a boundary root if present can be peeled from the leaves, leaving no unmatched detector. A path between original vertices uses whole edges. Apply the corresponding bit frame to the observed final data and read a logical column.

We use repeatedly the following locality test. For a sum of actual and/or realizing fault patterns with zero detector parity, the net data change has zero Z-check parity by telescoping. Hence every logical column has equal change. If the patterns together miss one column, the logical change is zero. In particular any such sum supported in a region of spatial span $o(d)$ in rotated coordinates is harmless. This also treats a fault giving zero events and any pair giving the same graph edge, since their support stays near a common endpoint in the latter case.

Cancel even multiplicities of errors on each edge. For each remaining edge keep one distinct actual faulty location representing it. Denote the odd edge set by $E$. Deleted terms are harmless by the locality test. Active detector seeds are precisely the odd detector endpoints of $E$. An event-free set of edges can still be topologically relevant and is included in the grouping below.

## 3. Retirement in the actual growth history

Distances are lengths, with each half-edge costing $1/2$. Extend the stopped UF history by idling. Let $d_0$ be the original graph distance. At stage $k\ge0$ put
$$
 m=2^k,\quad M=2m-1,\qquad B_k=3\ (k=0),\quad B_k=6M\ (k\ge1),\quad T_k=2M.
$$
Time counts half-steps from the very start. Initially all edges of $E$ remain. In the metric $d_k$ group remaining edges transitively by distances $\le B_k$ between their supports (endpoints and midpoint). At time $T_k$ retire the groups with at most $M$ edges. For each such group archive individually every actual UF cluster containing any of its seeds at that time. Form $d_{k+1}$ by setting distances inside **each archived cluster separately** to zero in $d_k$ and using shortest paths. Unretired groups retain their edges. No UF operation uses this metric.

Tag each seed by one incident error edge. All incident error edges stay together until retirement because their supports meet. Thus the detector boundary of each group is exactly its tagged seeds. Groups can only coalesce as the metric decreases and the cutoff increases. In particular before stage $k$ every remaining group has at least $m$ edges.

We prove that retirement is legal and control its metric cost. At the previous retirement time (time zero for $k=0$), call tags on remaining edges live. A cluster with no live tag is valid with zero $d_k$-diameter. In a cluster with live tags every point is within $t/2$ in $d_k$ of a live seed in that cluster. These assertions start with singletons. Between retirements the distance assertion propagates by one half-step: expanding points have such a predecessor, stationary tag-free pieces have zero diameter, and overlaps preserve the estimate. A tag-free piece can only be absorbed, never initiate growth. Thus through $T_k$ no cluster can combine live tags from distinct current groups, as this would put their seeds within $2M<B_k$. At retirement a cluster therefore either loses all live tags or keeps them all. The former is made zero-diameter and the latter keeps the distance property. Validity of those retired is proved next, completing the induction.

Fix a group $A$ to be retired. Throughout its history to $T_k$, any cluster with a tag of $A$ contains no other still-live group, and previously retired tags in it enter as whole valid blocks. More precisely, tags retired at an earlier stage did not meet the surviving tags before their retirement, by separation at that earlier stage. Thereafter clusters never split. Taking maximal absorbed archived blocks counts them disjointly. An invalid cluster has no boundary and is odd, so it contains an odd number of seeds of $A$. Regard $A$ as a chain of $2|A|$ half-edges. By parity at least one such half-edge crosses out of this cluster, since all non-detector midpoints have even degree and no boundary vertex is inside. Growth consumes it: both ends are forever after in one cluster.

Count one crossing per growing cluster with tags of $A$. In a tick at most two clusters can charge the same half-edge. In distinct ticks it cannot recur. There are at most $4|A|$ such growth operations and at most $2|A|$ ticks having any of them. Once all clusters with these tags are valid, they cannot be reactivated before $T_k$ by another group. To see this also **before** earlier retirements, at each earlier stage the still-live groups containing these tags are subsets of $A$, by nesting. No outside live tag can meet them and a previously archived tag-free block cannot start growth. Hence the growth ticks form an initial interval and the clusters are valid by $2|A|\le T_k$.

In $d_k$ the sum of diameters archived for $A$ is at most $4M$. Trace their histories from singletons containing its seeds. A growth enlarges diameter by at most one, merging overlapping pieces costs at most the sum of diameters, and an earlier archived block costs zero. These credits remain valid in $d_k$ even for earlier ticks. For $k=0$ use the sharper bound 2: an isolated interior edge has two seeds meeting after one half-step, or one seed reaches the boundary in two half-steps. This completes the retirement argument.

## 4. The cost of old clusters and deterministic localization

A path between supports of edges surviving stage $k$ satisfies, on minimizing,
$$
 d_k(e,f)\le 2d_{k+1}(e,f).
$$
Indeed, lift a shortest path with the new zero shortcuts back to $d_k$. Allow a direct zero jump between any two points of an archived cluster. Remove redundant visits so that each newly archived cluster is used at most once. The cost charged to each distinct newly retired group is at most $4M$, or 2 at stage zero. Between consecutive different groups of new jumps the unchanged part costs at least $B_k-2M=4M$ for $k\ge1$, since each jump endpoint is within $M$ of one of that group's seeds in $d_k$. From a surviving edge to the first group it costs at least $B_k-M$. At stage zero original distances between distinct groups' edge supports are integers strictly greater than 3, so the corresponding gaps are at least 2 and 3. These disjoint portions pay for the first group and each change of group, even if a group recurs. This proves the factor two. With arbitrary endpoints $x,y$ the first payment can be missing, giving
$$
 d_k(x,y)\le2d_{k+1}(x,y)+4M.
$$
Infinite distances need no estimate. These path arguments allow old zero jumps for free on both sides.

In particular an actual grouping link at stage $k$ has original support distance at most $R_k=2^k B_k$. For arbitrary points,
$$
 d_0(x,y)\le 2^k d_k(x,y)+\sum_{i<k}2^i\,4(2^{i+1}-1)
 \le m d_k(x,y)+3m^2.
$$
The same estimates apply when the edges under consideration are about to retire. A retiring group has at most $M$ edges linked by distances at most $R_k$ in the original graph, hence support diameter at most $M(1+R_k)$. Its archived clusters are within $mM+3m^2$ of this support by the live-seed property. Thus the whole region has original graph diameter $O(m^3)$. This controls physical span: one original graph edge moves at most one unit in rotated coordinates, interpolating linearly at midpoints. Each relevant location and its final data pattern add at most two units per side.

Choose $K$ so $2^K$ is the largest power of two at most $d^{1/4}$. Suppose no edges remain at the start of stage $K$. All retired regions then have span $o(d)$. For each retiring group pair its seeds provisionally inside its archived clusters. This is possible even in the presence of older tags: absent boundary, total parity and the absorbed older parities are even, and at a boundary no terminal parity is needed. With its actual errors this provisional correction has zero detector parity and by Section 2 no logical effect. The sum of provisional corrections differs from the real erasure correction by a chain with zero detector parity **in each final cluster**. Indeed all provisional paths stay inside their descendants, and each seed was paired once. Each final cluster is itself an archived cluster at its last retirement, since after all tags retire every cluster is valid. The same locality test applies to these differences. This accounts also for groups with no tagged seed. Thus a logical flip requires a surviving group with at least $2^K$ edges.

## 5. Weighted witness enumeration

Take an entire surviving group formed at stage $K-1$. Its distinct representative locations are faulty, all their earlier groups were retained whole, and before stage $k$ each such group has mass at least $2^k$. Connect the representative locations in stage order, using a spanning tree of new links between earlier components at each stage. An actual edge link yields anchor sup distance at most $R_k+2$ by Section 2 (if the closest point is a midpoint one may choose a closest detector endpoint, or the leaf at its detector's position). For a fixed parent anchor and fixed type of the child root, the number of possible translates is at most
$$
 J_k=(2R_k+5)^3.
$$
Even a fractional translate of the unit lattice meets an interval of integral length $2R_k+4$ in at most $2R_k+5$ points. Fault variants at a given location cost **no** multiplicity. We count existence of a location tree subject only to the anchor condition, dropping all restrictions on which Pauli made each link. A specified set of $n$ distinct locations has probability at most $p^n$ regardless of Pauli choices.

Write $p_*=10^{-8}$. Use a rooted tree with the root translation fixed and type summed, and the following series with nonnegative coefficients:
$$
 H_0(z)=36p_*z,\qquad U_k=H_k(z\exp(J_k U_k)),\qquad
 H_{k+1}=[\text{degrees }\ge 2^{k+1}]\,U_k .
$$
Here the implicit series is obtained by iteration from zero. To justify the majorant, contract earlier trees and root the resulting tree at the component containing the distinguished leaf. An earlier tree on $j$ leaves attaching $r$ child trees has at most $j$ choices of parent leaf for each child. Each child is rooted at its attachment leaf, with the translations bounded uniformly for each choice of types by $J_k$. Each actual embedded set of branches has $r!$ orderings because their locations are disjoint. Enumerate ordered choices, then divide by $r!$ and relax the disjointness constraints in the upper bound. Summing gives $\exp(j J_k U_k)$, which proves the stated substitution by induction on height. Keeping only sizes at least $2^{k+1}$ preserves the actual retained trees. Each witness needs just one tree. There are $O(d^3)$ root translations. Therefore the union bound on failure is $O(d^3) H_K(1)$.

## 6. Radius budget

Define $h_k=1/(2\cdot 2^k J_k)$, $\alpha_0=\log(h_0/(36p_*))$ and, with $m=2^k$,
$$
 \alpha_{k+1}=\alpha_k-\frac{1+\log(2J_{k+1}/J_k)}{2m}.
$$
Then $H_k(e^{\alpha_k})\le h_k$. In fact the first decrease $J_k h_k=1/(2m)$ keeps the iterates defining $U_k$ bounded by $h_k$. Truncation leaves degrees at least $2m$, so the additional decrease multiplies the bound by at most $J_k/(2J_{k+1})$, as required. Telescoping the convergent log sum gives
$$
 \alpha_\infty=-\log(4e\cdot 36p_*G),\qquad
 \log G=\sum_{k\ge0}2^{-k-1}\log J_k .
$$
Here $J_0=11^3$, $J_1=77^3$, and $J_k\le24^3\,64^k$ for $k\ge2$, since $2R_k+5=24m^2-12m+5$ there. The weights from $k=2$ sum to $1/4$ and their first moment is $3/4$. Hence
$$
 G^4\le (11^3)^2\,77^3\,24^3\,64^3<233000^4,\qquad
 4e\cdot36p_*G<0.92
$$
using $e<2.72$. Thus $H_K(1)\le h_K \exp(-\alpha_\infty 2^K)$ and the union bound tends to zero. All bounds hold uniformly over the stated noise laws, proving the claim.
