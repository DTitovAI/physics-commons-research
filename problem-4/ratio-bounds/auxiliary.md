# A strict ratio bound for endpoint data and unrestricted auxiliary Paulis

Denis Titov (DTitovAI), 6 December 2026. AI-assisted mathematical supplement for cubic-lattice Problem 4. A necessary condition for a broad class of constructions, independent of unit-cell size. No conclusion about unrestricted encodings is implied.

**Theorem.** On the infinite cubic lattice suppose the parity of each fermion is a single $Z$ on its own data qubit. For every nearest-neighbour edge assume the only **data** qubits touched by its Pauli word are the endpoints. The word may also use arbitrary finitely many auxiliary qubits at arbitrary offsets. For a periodic encoding with $M$ modes and $K$ auxiliary qubits per translation cell, the exact physical Pauli commutations imply
$$
 2K>M,\qquad Q=M+K\ge\lfloor3M/2\rfloor+1.
$$
There is no physical weight bound in this theorem. In particular weight four cannot attain ratio $3/2$ within this class. With single-site parities, a construction at that ratio must have at least one edge using a $Z$ on a nonendpoint data qubit. The other possibility is to leave the single-site parity class.

## 1. Split the endpoint axes

At a data endpoint the edge letter must be $X$ or $Y$ since it anticommutes with the parity. Split each vertex into two possible nodes, one for each letter, and keep just the nonempty nodes. Join the two selected nodes for each edge. The new infinite graph $H$ is periodic. Each original vertex becomes a node of degree six or two nodes of positive degrees adding to six. At every node there is at most one edge in each signed coordinate direction.

Write $A_e$ for the auxiliary part of edge $e$. Two incident original edges with unlike endpoint letters already anticommute on the data and their auxiliary parts must commute. With equal letters the auxiliary parts must anticommute. Thus $A_e$ and $A_f$ pair exactly by the parity of common endpoints in $H$, including zero for an edge with itself.

Use the Laurent ring $R=\mathbb F_2[x^{\pm1},y^{\pm1},z^{\pm1}]$, with bar inverting the variables, and its fraction field $F$. Take one representative of each edge and each active node per cell. The columns of $B$ are the binary endpoint incidences in $H$ with monomials recording the cell displacements. The columns of $A$ record the auxiliary Pauli coordinates on the $K$ types. Equality of all translated commutations says
$$
 G=\bar B^T B=\bar A^T J A,\qquad \operatorname{rank}_F G\le 2K.
$$

## 2. The exact incidence rank

Consider each connected component of the finite quotient of $H$ by cell translations. Let $n$ be its number of nodes. Choose representatives along a lifted spanning tree so all its tree incidences are ordinary two-ones columns. Remaining edges have a displacement monomial $m$ and endpoint coefficients $1,m$, possibly at the same node. These displacements generate the period subgroup of a connected lift, since they are the translations around fundamental cycles.

* If any displacement is nontrivial, the lift is infinite. The tree spans the zero-sum hyperplane and a column of sum $1+m\ne0$ gives full row rank over $F$. The incidence Gram rank is $n$.
* Otherwise the lift is finite and isomorphic to this component. The column space is the zero-sum hyperplane. The restricted dot product has a one-dimensional radical if $n$ is even and zero radical if $n$ is odd. The Gram rank is $n-2$ for even $n$, $n-1$ for odd $n$.

These ranks add over the components. No assumption that different components use different auxiliary qubits is needed.

## 3. A charge count on the cubic lattice

Give each active node of degree $d$ a charge $c(d)$ as follows.
$$
 c(1)=1,\qquad c(2)=c(3)=c(4)=1/2,\qquad c(5)=c(6)=0 .
$$
An unsplit vertex has zero charge. Each split vertex has total charge one. If the cell has $N$ active nodes, the sum of all charges is $N-M$.

The rank loss from $n$ in Section 2 is at most the charge of its component. For an infinite lift this is immediate. In a finite lift order the nodes by a generic linear functional of their positions, breaking ties between the two possible nodes at a common site. A node has at most three neighbours above and three below. Thus for $n\ge4$ the first two and last two nodes all have degree at most four. The total charge is at least two. When $n=3$ the charge is at least $3/2$ and the loss is one. When $n=2$ both nodes have degree one and the loss is two. Isolated finite nodes were discarded.

We need the equality cases. An infinite lift with zero charge has minimum degree five. A finite lift with equality is a single edge or a four-cycle. To prove this, odd orders have strict slack. At order four equality requires minimum degree two, which forces a four-cycle by simplicity and bipartiteness. At even order $n\ge6$, equality would require exactly four nodes of degree at most four, no leaves, and at least two nodes of degree at least five. No coordinate can be constant, since that would cap every degree at four. On a top or bottom coordinate plane, at least the first two and last two nodes in a generic tangential order have degree at most four, counting overlaps only once. Indeed they have at most three neighbours in the plane and at most one off it. Each such plane contains at least two nodes since there are no leaves. The two extreme planes of each axis now have exactly two nodes each and together contain all four low-degree nodes. All four are therefore corners of the bounding box. Every higher-degree node is strictly interior, so each box side spans at least two unit steps. A corner then has no possible neighbour, since a unit step from it within the box remains on the boundary but is not a corner. This contradicts connectivity.

Summing gives $\operatorname{rank}_F G\ge N-(N-M)=M$. Suppose $2K\le M$. All inequalities are equalities, and $A$ has full row rank $2K$ over $F$. A four-cycle would have degree-two nodes whose partners at the same sites have degree four. No equality component can contain a degree-four node. Therefore the only finite components are single edges. At each original site there is exactly one node of degree five or six, because a degree-one node is paired with a degree-five node. In particular some infinite component exists.

## 4. Saturation contradicts two independent translations

Every finite closed chain in $H$ now has **zero** auxiliary Pauli column, ignoring phase. Indeed for any such chain vector $w$ one has $Bw=0$, so $\bar A^T JAw=0$. Full row rank of $A$ makes $\bar A^T J$ injective over $F$, giving $Aw=0$.

Take an infinite connected lift of minimum degree five. Its period subgroup has rank at least two. Otherwise choose a nonzero real linear functional annihilating its translations with at least two nonzero coordinate coefficients. Such a functional exists because the annihilator has dimension at least two. The lift consists of finitely many node representatives modulo the period subgroup, so the functional attains a maximum. At a maximizing node at least two of the six incident directions are missing. This contradicts degree at least five.

Choose independent periods with monomials $u,v$ and let $P_u,P_v$ denote the auxiliary words of two paths from a fixed node to its respective translates. Following the two paths in either order gives a finite closed chain on taking their difference. Consequently
$$
 (1+v)P_u=(1+u)P_v .
$$
The two binomials are coprime in the Laurent ring. A unimodular change of variables sends $u$ to $x^a$ with $a>0$ and $v$ to $x^b y^c z^d$ with $(c,d)\ne(0,0)$. Every irreducible factor of $1+x^a$ is univariate in $x$ up to units, and none divides the other binomial, whose two distinct transverse coefficients are units. Therefore $P_u=(1+u)W$ with $W$ a Laurent Pauli vector. The endpoint rule also gives
$$
 \bar P_u^T J P_u=(1+\bar u)(1+u).
$$
Cancelling the nonzero scalar yields $\bar W^T J W=1$. Evaluating at one contradicts the alternating binary symplectic form. This excludes equality and proves the theorem.

## Limits and checks

The spectator-free assumption applies only to data qubits. The argument permits shared auxiliaries, arbitrary periods and unrestricted auxiliary weight. A single unrelated data $Z$ can change the incidence calculation in Section 1, so this proof must not be extended to that situation. The argument uses no stabilizer-rank assumption and no claims about codespace-only commutations. The accompanying finite tests check ingredients and examples. The mathematical argument above is needed for the unbounded statement.
