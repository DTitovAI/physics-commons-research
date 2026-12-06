# Weight three is impossible on the cubic lattice, and a cell needs at least two qubits beyond its mode count

Denis Titov, independent researcher. AI-assisted partial result for [Physics Commons Problem 4](https://openrsi.foundation/openrsi-physics/#task-fermion-encoding-lattice-v2). The upper witness is [here](submission/encoding.json). The two lower bounds below are analytic and independent of it.

## Statements

Use a single Pauli word per vertex and edge. Distinct vertices commute. A vertex anticommutes exactly with its incident edges. Distinct edges anticommute exactly when they share an endpoint. These are exact Pauli commutations before projecting to the code. Ignore phases when counting support or testing commutation.

* **Weight theorem.** On any infinite connected simple triangle-free 6-regular graph the maximum weight of
$$
 V_u,\ V_v,\ E_{uv},\ V_u E_{uv},\ E_{uv} V_v,\ V_u E_{uv}V_v,\ V_uV_v
$$
over edges is at least four. This does not assume a particular stabilizer, on-site parity, translation symmetry, qubit count or metric locality. The supplied cubic code attains four.
* **Cell theorem.** For a connected periodic lattice with a free action of the translation group $\mathbb Z^d$, $M$ mode representatives and $Q$ qubit representatives per cell, any equivariant finite-support Pauli templates with these commutations require $Q\ge M+d-1$. In particular $Q\ge M+2$ in dimension three, irrespective of weight. Thus the supplied four-qubit two-mode code attains the minimum for its cell size. A ratio at most $3/2$ in three dimensions requires $M\ge4$.

We do not prove that the ratio two is optimal over larger cells. The improvement claimed here is a pair of converse bounds. The achievable ratio two at weight four was already reported by the project.

## 1. Two elementary facts

A Pauli word on $s$ qubits modulo phase is a binary vector in $2s$ dimensions with alternating form $\langle(x,z),(x',z')\rangle=x\cdot z'+z\cdot x'$. Value one denotes anticommutation. An independent commuting family has size at most $s$ by nondegeneracy. A pairwise anticommuting family has size at most $2s+1$, since its Gram matrix has zero diagonal and all off-diagonal entries one, of rank at least the family size minus one. If all its members also anticommute with a specified additional word then there are at most $2s$ members.

Every finite set of different vertex words is independent modulo phase. Indeed, a product on any nonempty finite subset anticommutes with an edge crossing its cut, and such an edge exists by connectivity and infinitude. In particular, even when total parity is fixed on finite tori, no relation among just the seven vertices of an infinite lattice star can be used.

## 2. Eliminate multi-qubit vertex words at weight three

Assume that every listed weight is at most three. Fix a vertex with $P=V_u$ of support $S$ of size $k$. On its support change local Pauli axes so $P=Z^{\otimes k}$. For each of the six neighbours $v$ form a pair

$$
 F_v=E_{uv},\qquad G_v=E_{uv}V_v.
$$

The twelve words are pairwise anticommuting. Within one pair this follows from incidence, and across pairs only the two edges anticommute. Every word $W$ in the family anticommutes with $P$, and *both* $W$ and $PW$ have weight at most three. Moreover $F_vG_v=V_v$ up to phase.

For $k=2$ or $3$, each such $W$ has at most one site outside $S$. In fact on $S$ the total of the two weights of $W$ and $PW$ is $k$ plus the number of X or Y entries, hence at least $k+1$. Their maximum there is at least two, and their exterior supports coincide.

**Case $k=2$.** The seven independent commuting vertices $P,V_v$ need at least seven sites in their union. They lie in $S$ and the union of the twelve exterior supports. Thus at least five distinct exterior sites occur. Choose one word for each. Their restrictions to $S$ still anticommute pairwise since their exterior sites are distinct, and all anticommute with $P$. This exceeds the bound $2k=4$. This case is excluded at every vertex.

**Case $k=3$.** Each neighbouring $V_v$ itself has at most one exterior site because $V_v$ and $PV_v$ both have weight at most three and their interior weights sum to at least three. At least four distinct exterior sites must occur among the neighbouring vertices by independence. Choose four neighbours representing distinct exterior sites. For each, the pair $F_v,G_v$ has at least one exterior entry and any exterior entries must be at the selected site. Otherwise their product would have zero or two exterior sites.

A selected $V_v$ cannot have weight one, since $PV_v$ would then have weight four. Weight two was just excluded. It therefore has two interior entries and one exterior entry. On $S$ it commutes with $P$. If the two interior entries both differed from Z, then $PV_v$ would have weight four. Consequently they are both Z. Denote the third interior position by $i$.

Suppose both members of one selected pair touch its exterior site. They have different exterior axes, since the product is nontrivial there. Each of their interior restrictions has exactly one X or Y and exactly one Z. Indeed the two interior weights of $W,PW$ are both at most two and their sum is at least four, forcing equality and a single transverse axis. Multiplication by the two Z entries of $V_v$ takes one restriction to the other. The transverse axis must be at $i$. If it were at one of the two Z positions, multiplication would toggle the sole other Z position of $V_v$ between I and Z and change the interior weight. Thus the restrictions have a common transverse letter at $i$ and differ in which of the two other sites carries Z.

Pick one word with an exterior entry from each of the other three selected pairs. Its restriction must anticommute with both restrictions of the first pair, since the exterior sites are different. It therefore commutes with their product, the two interior Z letters. Having exactly one transverse axis, it too must place it at $i$. But among three such restrictions at least two have the same transverse letter at $i$ and then commute everywhere, including on their distinct exterior sites. This is impossible.

We are left with four pairs each having one member wholly internal and one member at its own exterior site. All eight restrictions to $S$ anticommute pairwise because no two words share an exterior site. They also anticommute with $P$, violating $2k=6$. This excludes weight three for a vertex.

## 3. Eliminate one-qubit vertices

All vertex words now occupy single, distinct sites by independence and commutation. Rotate their axes to Z. Every edge must have X or Y on its endpoint qubits, and at most one extra letter. An extra on another vertex qubit must be Z, while an extra on an auxiliary qubit may be any Pauli axis.

At a vertex group the six incident edges by their X or Y letter there. Within a group the common letter does not contribute to anticommutation. Consider one group of size $m$.

1. If two members have auxiliary extras, these must be on the same auxiliary with different axes. An edge lacking an auxiliary cannot anticommute with both of them, because its one spare Z could hit only one of their two other endpoints. Hence this entire group uses that auxiliary and $m\le3$.
2. If exactly one member has an auxiliary extra, each other member must target that edge's other endpoint with its spare Z. Any two such other members commute, so $m\le2$.
3. With no auxiliary extras, draw an arrow from one member to another if the first puts a spare Z on the second's other endpoint. Every pair needs exactly one arrow. There are at most $m$ arrows, giving $\binom m2\le m$. Equality for $m=3$ requires one outgoing arrow from each member, forming a directed three-cycle.

Both groups therefore have size three. Each is an auxiliary triple or a directed three-cycle. An edge with a spare Z must belong to a three-cycle at *both* ends. Its spare site would have to be a third vertex adjacent to both endpoints, forbidden by triangle-freeness. Thus every group is an auxiliary triple.

Fix any edge $uv$. At each end the other two members of its group use the same auxiliary as $uv$ and the two remaining, distinct axes. A member at the $v$ end is disjoint in graph endpoints from both other members at the $u$ end since there are no triangles. It must commute with both. Its only shared qubit with either is the auxiliary, and its nonidentity letter cannot commute with both distinct axes. This final contradiction proves the weight theorem.

Only the last case used the absence of triangles. The local exclusions have a second, finite verification in [local_check.py](local_check.py).

## 4. A separate cell-size obstruction

Write $R=\mathbb F_2[x_1^{\pm1},\ldots,x_d^{\pm1}]$, with the bar inverting each variable. A finite Pauli template is a column $p\in R^{2Q}$ whose monomials record translations of qubit representatives. The coefficient at translation $a$ in
$$
 [p,q]=\bar p^t J q,\qquad J=\begin{pmatrix}0&I\\ I&0\end{pmatrix},
$$
is the ordinary symplectic pairing of the translate of $p$ by $a$ with $q$. Write $p(1)$ for the binary column summing entries of each qubit type over the cells. The form at $1$ is the ordinary alternating form on $2Q$ bits.

Choose a root mode in the cell. Let $D_i$ be the product modulo phase of the edge words along a finite path from the root to its translate by the $i$th cell vector. Let $B_a$ denote the $M-1$ nonroot vertex representatives. Edge paths pair by the parity of their common boundary vertices. Indeed the pairing of two individual edges is the dot product of their endpoint indicators, even for equal edges where both sides are zero. Bilinearity cancels intermediate vertices. A vertex pairs with a path by the same endpoint rule. Consequently

$$
 [D_i,D_j]=\overline{(1+x_i)}(1+x_j),\quad
 [B_a,D_i]=[B_a,B_b]=0.
$$

In particular all $M-1+d$ folded columns $B_a(1),D_i(1)$ span an isotropic space. We show they are independent. A relation using only $B_a(1)$ is impossible by pairing it with the folded path from the root to a chosen nonroot representative. This detects precisely that representative.

Suppose now that $p$ is a binary combination of the original columns using at least one $D_i$ with $p(1)=0$. Specialize $x_i=1+t$ and all other variables to one in $\mathbb F_2[t]/(t^3)$. The bar sends $t$ to $t+t^2$. Since the specialized $p$ has no constant term, write $p=t a+t^2 b$ over the binary field. Then
$$
 [p,p]=t^2 a^tJa=0.
$$
But the endpoint formula gives $[p,p]=(t+t^2)t=t^2\ne0$, since all other translation directions vanished. This contradiction proves independence. Isotropy now gives $M-1+d\le Q$. The argument is local in the Laurent variables and needs no assumption about stabilizer ranks, boundary signs, or allowed periods.

## 5. Sharpness for the exhibited cell

For the upper witness use two data sites per cell in the x direction and two auxiliary qubits. Vertex words are single Z letters. The search fixes the first endpoint of each positive y edge to X by a local axis swap, tries the remaining endpoint axes and up to two auxiliary entries, and rejects a pair of templates whenever the parity of anticommutation at any relative displacement disagrees with the endpoint incidence parity. Auxiliary sites are relabelled in order of use and their axes fixed on first appearances. For obtaining a witness the search also anchors a new auxiliary at the current cell, a restriction that need not preserve completeness. No impossibility statement relies on this search.

The selected output has five edges of weight four and one of weight three per cell. Each edge has a transverse Pauli letter at each endpoint, so multiplying by either or both endpoint Z letters preserves weight. Density pairs have weight two. The builder chooses edge signs making empty-support plaquette products positive and uses all remaining signed plaquette products as local stabilizers, translating their origins into the allowed box. The [unaltered project verifier](check_output.txt) checks the complete witness including signs, ranks and counting on all required periodic boxes. It certifies the upper example only. Together with Sections 1–4 this gives the exact minimum weight four on the cubic lattice and the simultaneous minimum $Q=4$ for $M=2$ at that weight.
