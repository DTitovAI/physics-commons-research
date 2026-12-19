# A controllable binary square

This is the finite starting lemma for [growth by layers](square.md). Occupancies 0 and 1 are legal for every $d\ge2$. All moves in this file fit in $3\times3$.

Write $T_R$ for the three totals (particle number and two first moments) on a rectangle. Regard these as a functional on affine functions $p$ of the site coordinates, pairing $p$ with the occupations. Use the norm
$$
 \|F\|_R=\sup_{\max_R |p|\le1}|F(p)|.
$$
Let $B$ be a square of side $b$ divisible by four. For **every fixed** $D$ and all sufficiently large such $b$, every integer triple $T$ within $Db$ in this norm of constant filling $1/2$ has a distinguished component of binary configurations. In addition, a prescribed boundary edit of the form in Section 3 can be performed on a suitable representative and lands in the distinguished component of the changed triple whenever both triples are in this range. The edit by itself need not conserve the totals on $B$. Its use will always be part of a conserving move in a larger box.

## 1. Finite lemma

Tile $B$ by $4\times4$ squares. In coordinates $0\le x,y\le3$ of a tile its label is
$$
 q=\sum n-8,\qquad u=\sum (x-1)n-4,\qquad v=\sum (y-1)n-4.
$$
Thus the change relative to half filling consists of charge $q$ placed at the anchor $(1,1)$ plus moment $(u,v)$. For each attainable label select the largest internal connected component of binary fillings, breaking ties by the least binary word (bit $x+4y$). Call the following labels regular:
$$
 |q|\le1,\qquad |u|,|v|\le2 .
$$

The finite facts used here are certified by [tiles.py](tiles.py). To reproduce the enumeration, for each of the four $3\times3$ squares group all $2^{16}$ words by outside bits and the three inside sums. Union each group using edges to its first member. This gives exactly the internal components since every smaller allowed rectangle fits inside such a square. To test an edit on a tile, search its selected component for a word with the required bits whose edit belongs to the selected component of its new label. Between edits the tile can be reconfigured internally. The smallest of the 75 regular components has 108 words.

Here are the interface rules in full. For two horizontally adjacent tiles $A$ on the left and $B'$ on the right, coordinates are local to the respective tile. The identical rules apply after transposition.

* **Tangential moment.** A single unit of $v$ can be exchanged in either direction whenever both final labels are regular. Use opposite hops between heights 1 and 2 in the touching columns. The test enumerates every regular input with room for the increment, at both columns. Reversal gives the decrements.
* **Normal moment.** One unit of $u$ can be transferred from $B'$ to $A$ whenever both final labels are regular. First remove $(3,1)$ on $A$. On $B'$ add $(0,1),(0,2)$ and remove $(1,2)$. Next remove $(0,1)$ on $B'$. On $A$ add $(3,1),(3,2)$ and remove $(2,2)$. Each joint edit is two opposite unit hops on adjacent rows inside three columns. The changes of the two local $u$ values are $(-2,-2)$ then $(3,1)$. The intermediate labels may leave the regular box. The program checks both successive edits through the **same selected intermediate component** for each possible input. Reversal supplies the opposite exchange.
* **Charge.** The first joint edit of the preceding rule transfers one particle from $A$ to $B'$ when both start with $(u,v)=(1,0)$ and charges permit the change inside $[-1,1]$. Both end at $(-1,0)$. The reverse starts with $(-1,0)$ on each and ends at $(1,0)$.

All tests on the two tiles can be combined freely because the listed edits have fixed positions. Matching a successful test at unrelated positions would be insufficient.

## 2. From tiles to a square

Use configurations in the product of selected regular components. Let $a_i$ denote the anchor of tile $i$ in square coordinates. For fixed total $T$, a choice of $q_i$ determines the two *residual moments* $R=(\sum u_i,\sum v_i)$ after subtracting the half-filled reference and $\sum_i q_i a_i$ in the moments. Put in our distinguished set every such configuration with $\|R\|_\infty\le b^{3/2}$. This is a condition on the total residual, not on its distribution. We show the set is nonempty and connected by paths allowed to leave it.

**Realization with any one regular label prescribed.** The total residual can be kept $O(b)$. To see this, fix the specified label, and first solve for real charges $q_i\in[-1,1]$ on the other tiles, with both their local moments set to zero. For every affine $p$, the support function of the image of this cube is $\sum_i |p(a_i)|\ge c b^2 \max_B|p|$ for large $b$, even after deleting the specified tile. Indeed the maximum is at a corner and the function retains at least half its absolute maximum on a fixed small corner square, by the two coordinate slope bounds. Subtracting the specified label costs only a bounded amount in the functional norm. Separation of convex sets now gives feasibility for $Db+O(1)$.

An extreme solution has at most three nonintegral entries, since there are just three linear equations. Round these up or down to preserve their integer sum exactly. This costs $O(b)$ in the two ordinary moments. Distribute the remaining integral corrections over the unfixed $(u_i,v_i)$ boxes. There are $b^2/16-1$ such tiles. This realizes the required configuration, also for any prescribed member of the specified selected component.

**Routing.** For fixed tile charges any distribution of the two residual moments can be reached from any other with the same sums. Indeed the two coordinates can be moved independently by the moment rules on a connected grid. The same elementary routing fact applies to charges when moment reserves are available. For integer bins with common lower and upper bounds, send one unit from a surplus to a deficit along a simple path. Use each directed edge once, with the incoming edge first at each initially empty intermediate bin and the outgoing edge first at each full one. These precedence constraints on the edges of a path are acyclic. The intermediate balances return to their initial values. Repetition proves the fact.

For two prescribed tile charge vectors in the distinguished set, match unit surpluses to unit deficits. Each shipment changes the residual by the anchor difference of its endpoints, of norm at most $b$ in each coordinate. Order shipments so that the residual stays within $O(b)$ of the segment between its initial and final values. This uses the classical Steinitz rearrangement lemma in dimension two on the shipment vectors minus their mean. Their norms are at most $2b$ and their sum is zero. The empty list needs no rearrangement. Use shortest grid paths. During each shipment at most $O(b)$ individual transfers of distance four change the intermediate residual, so it remains bounded by $b^{3/2}+O(b)$. Consequently before each charge transfer we can redistribute the moments to set the two participating labels to the required $(u,v)$, since all remaining bins together have capacity of order $b^2$ in each direction. End by matching the desired moments and internal words. This proves the connectivity assertion. Use the containing component in the binary square as the distinguished component.

## 3. Boundary access

Adjoining a site to a side will require a unit increment on the exterior and three inner changes. In the boundary column remove a particle at transverse coordinate $t$ and one at $s$, then add one at $s$ in the next column inward. These three changes and the exterior increment are simultaneous. Use any adjacent $s$ in the same boundary tile. Allow a reflected side, transposition, reversal, and **any subset** of the three inner changes on a single boundary tile. Only the part falling in the original seed matters.

For each of these restrictions [tiles.py](tiles.py) verifies that **some** regular label admits the indicated bit changes with a regular final label, in the selected components. It checks all seven nonempty subsets and finds at least two possible input labels per test. Section 2 realizes the given total using that tile word with residual $O(b)$. After the edit the residual has changed by at most four in each coordinate, hence the new state lies in the distinguished set of its new total. All ordered adjacent pairs within the tile are tested. If only the transverse neighbor lies inside the seed, choose any adjacent placeholder for the missing first site and use the subset with its change deleted. If only the deeper column intersects the seed, its one changed site is now a first-column site on the seed. Use a single-site subset with the appropriate sign.

## 4. A bounded ordering fact

For completeness a weaker constant in the Steinitz rearrangement lemma suffices throughout. In dimension $r$, vectors of norm at most $M$ can be ordered so each partial sum lies within $2M(2r+1)$ of the corresponding linear interpolation between zero and their sum. Subtract their mean, doubling the norm bound. For the resulting zero-sum vectors $w_i$, use the polytope
$$
 0\le x_i\le1,\qquad \sum_i x_i w_i=0.
$$
Start at the zero vertex. Fix every coordinate already equal to one and follow edges increasing the sum of coordinates until the all-ones vertex is reached. This works since that vertex remains feasible and the feasible edge directions at a vertex generate its tangent cone. All vertices of the successive faces are vertices of the original polytope, so the path terminates. At any vertex at most $r$ coordinates are fractional by linear dependence. At an edge interior at most $r+1$ are fractional by the same dimension argument. List indices as they reach one, in arbitrary order within each batch. At a vertex the listed sum is cancelled by at most $r$ fractional contributions and each batch has at most $r+1$ new indices. This proves the bound, including vectors of zero norm.
