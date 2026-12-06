# Complete low-cost Pauli planes give a stronger Hubbard lower bound

Denis Titov (DTitovAI), independent researcher. OpenPhysics-Bench Problem 5. The research and drafting used OpenAI Codex (GPT-6).

## Theorem and scope

Let $C_L$ be the minimum total Pauli weight of the terms of the spinful Hubbard Hamiltonian on the open $L\times L$ square, with precisely the term counts in [Problem 5](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost). Allow every faithful encoding of its $4L^2$ Majoranas by pairwise anticommuting Pauli words on exactly $2L^2$ qubits. For every integer $L\ge 6$,

$$
\boxed{C_L\ge 30L^2-34L-32.}
$$

In particular $C_8\ge1616$ and $C_{16}\ge7104$. Spins may mix. The gain over the [revision of issue 194](https://github.com/OpenRSI-Foundation/physics-commons/issues/194#issuecomment-7415817498) is $6L-20$. The leading coefficient stays 30. The exact minima remain open.

We include both earlier proofs in this folder. The new step distinguishes the space containing individual low-cost axes from the smaller space containing all three axes of any complete low-cost qubit plane. We use this distinction at thresholds eight and nine.

## Set-up and inputs from the earlier proofs

Put $N=L^2$, $n=2N$. Work over $\mathbb F_2$. Each output qubit supplies the three nonzero axes $x,z,x+z$ in its two-dimensional plane of Majorana masks. The planes are nondegenerate, pairwise orthogonal and in direct sum for the alternating form

$$
 B(a,c)=a\cdot c + (|a|\bmod 2)(|c|\bmod 2).
$$

Write $w(a)$ for the number of Hamiltonian terms of odd intersection with $a$. The cost of an encoding is $\frac12\sum_a w(a)$ over its $3n$ axes. See [first proof, sections 1 and 2](proof.md).

After the bipartite relabelling, each spin has two layer sets $A_s,B_s$ on the square, with mismatch $D_s=A_s\triangle B_s$. Put $D=D_\uparrow\cup D_\downarrow$. For a grid set $X$ let $\partial X$ count its cut edges. Then

$$
 w=2|D|+\partial D_\uparrow+\partial D_\downarrow+2h,
$$

where $h$ counts, over both spins, the edges inside $D_s$ or its complement on which the first layer changes. Let $K$ be the span of the two full-spin masks. Translation by $K$ preserves costs and mismatches. Call $e_i+K$ a singleton class, with $e_i$ a single Majorana.

Write $F$ for the boundary, $F_2$ for the first two rings, $T$ for the corners, and $V$ for the corners with their immediate boundary neighbours. Their sizes are $b=4L-4$, $b'=8L-16$, 4 and 12. A pair consists of both Majoranas at a site for one spin. Let $P(S)$ span all such pairs on $S$, $E(S)$ all masks there, and $Q(S)$ masks of even parity at each site of $S$, supported there. Use $P$ for the pair space on the whole grid.

We use the low-cost containments and the grid facts of [the first proof, section 3](proof.md). In particular a cut of size at most three isolates, up to complement, at most two boundary vertices. Deleting an interior vertex or a boundary vertex outside $V$ leaves the connected grid without a bridge. We also use two results of [the spin-cut proof](spin_cut_bound.md). First, the number $z$ of physical axes in $K$ and the number $s$ in singleton classes satisfy $z+s\le8$. Second,

$$
 \sum_a (w(a)-10)_+ \ \ge\ 4(L^2-4L-2).
$$

The second estimate follows from the rank of restrictions to selected Majoranas and the one-spin terminal cut bound. It does not use the truncated sum refined here.

## Counting complete planes

Fix a cost threshold and a set of eligible axes. Suppose every eligible axis lies in $U$, while each qubit plane whose three axes are eligible lies in $W\subseteq U$. Then

$$
 \#\{\text{eligible axes}\}\le \dim U+\tfrac12\operatorname{rank}(B|_W).
$$

Indeed, a plane with zero, one, two or three eligible axes contributes respectively zero, one, two or two dimensions to their span. These contributions add by directness. Only the planes with three eligible axes contribute an extra axis. Their orthogonal direct sum is nondegenerate in $W$, proving the claim. Eligibility always concerns the individual axes. Two eligible axes may have an ineligible sum.

At thresholds 4 through 7 take the earlier containing spaces, omitting only singleton lifts outside the corresponding space. At threshold 8 omit all singleton lifts based outside $V$. At threshold 9 omit all singleton lifts based outside $F$. In each case an axis must also satisfy $w\le t$ to be eligible. The spaces for the last two thresholds are

$$
 U_8=P+E(F),\quad W_8=P+E(V)+Q(F\setminus V),\qquad
 U_9=P+E(F_2),\quad W_9=P+E(F).
$$

Individual containment in $U_t$ follows from the earlier proof, including the retained singletons. We prove the two complete-plane containments next.

### Threshold eight

Suppose an eligible axis has odd parity among the four Majoranas at some $u\in F\setminus V$. Exactly one spin mismatches there. We show that, modulo $K$, the axis consists of the two ends of a grid edge in one relabelled layer, from $u$ to one of its two noncorner boundary neighbours.

* For $|D|=1$ the base cost is $2+3=5$, hence $h\le1$. Deleting $u$ leaves a connected bridgeless grid. The other spin lives on the intact grid. Therefore $h=0$, giving an omitted singleton lift.
* For $|D|=2$ at most four units remain for the two cuts and $2h$. If both spins mismatch somewhere, both cuts must be two, forcing both mismatch sets to isolate corners. This cannot include $u$. With one spin active the only two-site cut of size at most four containing $u$ pairs it with a noncorner boundary neighbour. Indeed $u$ has degree three and no corner neighbour. An adjacent interior site gives cut five, and a nonadjacent site gives at least five. The allowed cut costs four, so $h=0$. The pair and its complement are connected. Complementing the spin if needed gives exactly the stated layer edge.
* For $|D|\ge3$ there are at most two units left for the cuts. Since $|D|\le4$, only one spin can mismatch, and its set would have to be a single corner. This is impossible.

In a complete eligible plane, any nonzero site-parity functional is one on exactly two axes. Take those two at $u$. Each is a layer edge as above. Such an edge is even in each spin, so its form with any member of $K$ vanishes. For the two axes to anticommute, the edges must share precisely one Majorana. They must therefore use the same layer and different neighbours of $u$. Their sum has two nonadjacent degree-three endpoints in that layer, of cost $3+3+4=10$. The third axis would be ineligible. Thus every complete eligible plane lies in $W_8$.

### Threshold nine

Suppose an eligible axis has an interior mismatch at $u$ for a specified spin. Modulo $K$ it must be an edge in one layer from $u$ to a noncorner boundary neighbour.

* For $|D|=1$ two active spins cost at least ten. For one active spin the base cost is six, so $h\le1$. The bridgeless deletion property again leaves only an omitted singleton lift.
* For $|D|=2$ at most five units remain. The spin mismatching at $u$ has cut at least four. A second active spin would need at least two more units. In the one-spin case, a two-site cut containing an interior site has size at least five, with equality only for adjacent interior and boundary sites. The boundary endpoint has degree three. Again $h=0$ and the pair and its complement are connected, giving one layer edge.
* For $|D|\ge3$ at most three units remain, forcing a single active spin with a cut of size at most three and at least three sites on its small side. This contradicts the grid bound.

For clarity, deleting the two adjacent sites in either edge case leaves a connected grid. For two sites on the same side, all other rows form a connected rectangle after rotation. For an inward edge, rotate it to the top two rows in one column. Every surviving vertex of those rows can descend to the intact rectangle below.

Apply the linear mismatch functional at $(u,s)$ to a complete eligible plane. A nonzero restriction selects two axes. Their edges must anticommute, hence use the same layer and different boundary neighbours of $u$. Those neighbours are nonadjacent degree-three sites. Their sum again costs ten. This proves the containment in $W_9$, including at inner corners with two possible boundary neighbours.

## Accounting

At threshold eight the twelve sites of $V$ contribute rank four each to $B|_{W_8}$, the remaining boundary sites rank two each and the interior pair space rank zero. Indeed the even space on four bits has the all-ones vector as its radical. Even blocks are orthogonal to all other sites. The unrestricted block on $V$ is nondegenerate since its dimension is even. Hence the rank is $2b+24$. At threshold nine $B|_{W_9}$ has rank $4b$. Applying the plane count gives the following caps before adding omitted singletons.

| $t$ | $U_t$ | $\dim U_t$ | $\operatorname{rank}(B|_{W_t})$ | cap |
|---|---|---:|---:|---:|
| 4, 5 | $K+P(T)$ | $10$ | $0$ | $10$ each |
| 6 | $K+P(F)+Q(T)$ | $2b+6$ | $8$ | $2b+10$ |
| 7 | $K+P(F)+E(V)$ | $2b+26$ | $48$ | $2b+50$ |
| 8 | $P+E(F)$ | $n+2b$ | $2b+24$ | $n+3b+12$ |
| 9 | $P+E(F_2)$ | $n+2b'$ | $4b$ | $n+2b'+2b$ |

Here $W_t=U_t$ through threshold seven. Compared with counting complete planes in $U_8,U_9$, the savings in the two caps are $b-12$ and $2(b'-b)$.

For thresholds zero through three the exact count is $z$ each. Every singleton lift is omitted at most four times. A corner singleton costs four and is retained from threshold seven. Other boundary singletons cost five and are retained at nine. Interior singletons cost six. Thus the extra count over the displayed caps, including thresholds zero through three, is at most $4z+4s\le32$. No independence of the choices at different thresholds is assumed.

Sum the ten inequalities for the number of axes of cost above $t$, writing $m_t$ for the displayed caps. This gives

$$
 \sum_a\min(w(a),10)
 \ge 30n-\sum_{t=4}^{9}m_t-32
 = 56L^2-52L-56.
$$

Add the earlier excess estimate and divide by two. This gives $30L^2-34L-32$ as claimed. The result is analytic. The [finite replay](verify_planes.py) tests the classifications, ranks, lifts and sharp failure examples for the local exclusions. The official cost checker only evaluates the unchanged example encodings.
