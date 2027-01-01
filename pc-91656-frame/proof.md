# A fixed-output 5n construction from two sorting windows around one phase circuit

Denis Titov (DTitovAI) · [PC-91656](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91656) · Partial result following [#16988](https://github.com/OpenRSI-Foundation/physics-commons/issues/16988)

## 1. Scope

Use adjacent CNOTs on a path, with arbitrary single-qubit Cliffords free. No wires, measurements or output permutations are supplied. Throughout, matrices act on columns over the binary field. Write $J$ for reversal and
$$
 L_M(x,z)=(Mx,M^{-T}z),\qquad D_A(x,z)=(x,z+Ax).
$$
Let $H$ exchange the halves. In the chart from [T, §2] the given Clifford, up to output Hadamards and Pauli signs, is
$$
 C=D_B L_M H D_A,\quad A=A^T,\quad B=B^T,\quad M\text{ invertible}. \tag{1}
$$
For clarity, the image of the vertical Lagrangian has some horizontal projection $W$. Take a set of sites giving independent coordinates on $W$. Vertical elements of the image have lower coordinates exactly $W^\perp$ by isotropy and dimension, with the complementary sites giving independent coordinates there. Hadamards on those sites thus make the horizontal projection invertible. Its graph matrix $B$ is symmetric. After stripping off $D_B L_M H$ the vertical input is fixed pointwise, giving $D_A$. The symplectic map determines the Clifford up to Paulis and a global phase by nondegeneracy of the Pauli pairing. Signs can be corrected locally.

Use the pivot permutation $p$ of $MJ$ obtained by processing rows from the bottom and taking each leftmost remaining pivot modulo lower rows. The pivots in every suffix are determined by the ranks on initial column intervals in that suffix. Equivalently $MJ\in U P U$ for upper unitriangular $U$ (the two elements may differ) and $P_{i,p_i}=1$.

**Theorem.** For $n\ge2$ the fixed-output CNOT depth $D(C)$ satisfies:

1. $D(C)\le 5n-3+\operatorname{inv}(p)$. In particular $D(C)\le 5n-3$ for **every** upper triangular $MJ$, with no conditions on the phases.
2. Suppose $p$ preserves contiguous blocks of a partition of $[n]$. In each block of positions $a+1,\ldots,a+m$ let $h$ be the maximum of $|p_i-i|$. Then $D(C)\le5n$ if, in every block,
$$
 \min(m,2h)\le a+1,\qquad\text{or}\qquad a=0,\ m=2 . \tag{2}
$$
In particular arbitrary permutations are permitted inside the last $\lceil n/2\rceil$ positions if the preceding positions satisfy the recursive condition. The circuit uses only physical path edges, including at the block boundaries.
3. Without (2), define $b$ to be the maximum of zero and the excesses $\min(m,2h)-a-1$, ignoring an initial two-site block. Then $D(C)\le5n+2b$. The partition with a single block gives a bound within an additive constant of $5n$ for bounded displacement from the **identity**.

For $n=1$ the depth is zero. The general $5n$ question remains open. The earlier [T] random-input result controls deviations around the **reversed** flag and the cost of actual crossings in another pass. In particular, the example in [T, §6] has $p_i=i$, with all crossings marked. Part 1 covers it irrespective of that second parameter. This paper does not claim a better bound than [G, Theorem 3] on unrestricted worst-case depth. [Q] treats all inputs up to six wires.

## 2. The triangularization target

It suffices to produce a linear circuit $F$ with $F M J=U_0$ upper unitriangular, capable of absorbing arbitrary input or output diagonal Cliffords at its stated CNOT depth. Indeed $M=F^{-1}U_0 J$ and
$$
 C=(D_B L_{F^{-1}})\,H\,(L_{U_0^{-T}J}D_A).
$$
The first parenthesis costs at most the depth of $F$ by inversion. The last costs at most $3n$, as in [T, §4]. Here are details to specify both the phase convention and the output order.

Write $U_0^{-T}J=JV$ with $V$ upper unitriangular. Use the $n$ alternating rows of odd-even reversal. Each pair of input strands $i<j$ meets once. Optionally add strand $j$ to strand $i$ and then swap at the meeting. The relative transformation on the strands is an ordered product of upper elementary matrices. The entry $ij$ is the corresponding choice bit plus a polynomial in bits for shorter intervals, by expansion along strictly increasing index chains. This realizes any $V$. The physical reversal is part of $JV$.

For any two current linear forms $v,w$, the quadratic part of their CZ phase has coefficient vector $v\wedge w$ in the basis of off-diagonal binary monomials. The terms on the diagonal give free signs. The two forms on strands $i,j$ have leading coordinates $i,j$ with only higher corrections. Their wedge has leading pair $(i,j)$ in lexicographic order. The wedges therefore span all input quadratic phases. The diagonal of $A$ is local. A swap with an addition uses two CNOTs, and a CZ can be inserted for free when the XOR occurs:
$$
 v+w-(v\mathbin{\oplus}w)=2vw
$$
for bits interpreted as integers. A bare swap costs three CNOTs. With a CZ, conjugate a CNOT by Hadamards on its target and commute the outer Hadamard across the swap. This leaves a swap with an addition up to local gates. All boxes cost at most three. Free input phases remain free after all these choices since the wires still carry the same binary forms.

## 3. The one-way phase staircase

On adjacent rows compare the current pivot labels. If increasing, add the right row into the left, preserving both labels. If decreasing, interchange the labels by one of the two matrices
$$
 \begin{pmatrix}0&1\\1&1\end{pmatrix},\quad
 \begin{pmatrix}1&1\\1&0\end{pmatrix}.
$$
To see the choice, reduce both rows modulo deeper rows at their pivots. To make the new lower row start at the larger pivot, add the old lower row to the upper exactly when needed to kill the smaller pivot there. The new upper must be independent and retain the smaller pivot in the two-row quotient. The two boxes give exactly these alternatives, as in [G, §3.1]. Other pivot labels are unchanged. The cost is one layer for an increasing pair and two for a decreasing pair. Every box can absorb the wedge of its incoming forms by the XOR identity.

A sweep uses edges $1,2,\ldots,m-1$ in this order on the first $m$ wires. Take sweeps of sizes $n,n-1,\ldots,2$. This sorts the labels by repeatedly placing the maximum last. The increasing final permutation means the resulting matrix is upper unitriangular. There are exactly $\operatorname{inv}(p)$ two-layer boxes.

**Phase lemma.** The wedges of all boxes in these sweeps are a basis, for any choices among the three boxes. In one sweep let the input forms be $x_1,\ldots,x_m$, let $r_0=x_1$, and let the outputs of box $i$ be $y_i,r_i$. Because the upper right entry is one and the determinant is one,
$$
 y_i=\alpha_i r_{i-1}+x_{i+1},\qquad r_i=r_{i-1}+\delta_i y_i.
$$
Write $y_m=r_{m-1}$. The incoming wedge equals $y_i\wedge r_i$. Since $r_i=y_m+\sum_{j=i+1}^{m-1}\delta_j y_j$, this wedge reduces to $y_i\wedge y_m$ modulo wedges on the first $m-1$ output forms. These $m-1$ independent quotient coordinates, followed by induction on the prefix, prove the lemma. A diagonal Clifford remains diagonal on conjugation by an invertible binary linear map, so this also treats output phases and passes surrounded by arbitrary linear maps.

Number sweeps by $s=0,\ldots,n-2$. For unit durations put edge $i$ of sweep $s$ at time $i+2s$, $1\le i\le n-1-s$. These are disjoint layers respecting the sweep order on each wire, ending at $2n-3$. Lengthening one box by a slot can always be done by inserting a time layer. This proves part 1. In particular when $p$ is the identity the entire phase circuit consists of right-to-left CNOTs and is upper unitriangular.


## 4. Using both sides of the staircase

Use all the increasing-pair boxes of §3, meaning the same right-to-left CNOT at every position regardless of the current pivots. This upper unitriangular circuit $S$ preserves the whole pivot permutation, including when the order is arbitrary. Indeed it preserves each suffix row space. The phase lemma still holds.

In each block of (2) take $l=\min(m,2h)$ alternating odd-even comparison layers, with a free choice of the first parity. They sort the labels. For completeness the $m$ alternating layers sort from either parity, since their unconditional swaps reverse $m$ strands by moving to an endpoint, idling there for one step and moving back. Each pair crosses once. This reduced expression for reversal is a sorting network by the adjacent comparator braid and commutation rules (equivalently the odd-even transposition sorting theorem). For the $2h$ bound, threshold the labels at any cut $k$. Outside positions $k-h+1,\ldots,k+h$, intersected with the block, all binary labels are already final. No boundary comparison can change them. This leaves the usual alternating sort on at most $2h$ sites. Sorting at every threshold sorts the labels.

Divide these layers between a preliminary sort $P$ and a concluding sort $Q$, doing nothing on sorted comparisons. A swap of labels costs two slots as above. Recompute the bits for $Q$ from the rows **after** $S$. Only the comparison schedule passes unchanged through $S$. Then $F=QSP$ sorts all pivots and the phases can be absorbed by $S$ alone. The matrices $P,Q$ need not commute with $S$.

Here is a schedule using at most $2n+2b$ slots. The core $S$ is shifted by $1+b$ slots, leaving $2+b$ slots globally after the core. On edge $i\ge2$ a comparison must avoid the first and last core operations on edge $i-1$ as well as those on $i$. The core first uses either wire at $i-1+(1+b)$ and last uses one of them at $2n-1-i+(1+b)$. Thus $i-1+b$ slots are available before and $i+b$ after. For $i=1$ the capacities are $1+b,2+b$.

For a block starting after $a\ge1$ sites, put $d=a+b$. The leftmost edge has capacities $d,d+1$, and every other edge in this block has at least $d+1,d+2$. Split after $r=\min(l,\lceil d/2\rceil)$ rows. Place the preliminary rows from the start with two slots per row and the concluding rows ending at the final slot with two per row. If $d$ is odd the last preliminary row might need $d+1$ slots cumulatively. Choose its matching to avoid the leftmost edge. The concluding part has length at most $d+1$ slots. If $d$ is even the preliminary rows fit in $d$ slots. The concluding rows might take $d+2$ slots, so make their first matching avoid the leftmost edge. These choices require at most one parity constraint, since $l\le d+1$.

For $a=0$, a two-site block can use a single comparison in the last two slots. Otherwise $l\le b+1$. Use the preceding construction with $d=b$, which underestimates capacity on the first edge and is valid also on the second. The case $d=0$ permits one concluding row on even edges, if needed. Different blocks use disjoint wires. All interleaving with $S$ respects the order on every wire, hence implements $QSP$. This proves parts 2 and 3 via §2.

## 5. Size, obstruction and checks

For example, take a suffix of size $\lceil n/2\rceil$, then recurse on the remaining prefix down to one. Every invertible upper block triangular $MJ$ for this partition satisfies (2), since each block of rows has its pivots in the corresponding column block after later rows are eliminated. For block sizes $m_j$ the number of these matrices is
$$
 2^{(n^2-\sum_j m_j^2)/2}\prod_j|GL_{m_j}(2)|.
$$
We have $\sum_j m_j^2\ge n^2/3$ by induction, and $|GL_m(2)|=2^{m^2}\prod_{k=1}^m(1-2^{-k})\ge 2^{m^2-2}$ by bounding the product starting at $k=2$ below by $1-\sum_{k\ge2}2^{-k}$. There are $O(\log n)$ blocks. With the $2^{n(n+1)}$ independent pairs $A,B$ in (1), already without output Hadamards, this gives at least $2^{(5/3)n^2+n-O(\log n)}$ distinct symplectic maps covered at depth $5n$. Distinctness follows by recovering $M,B$ on the vertical input and then $A$. This counts a guaranteed class, without subtracting overlap with earlier sufficient tests.

The fixed one-way core cannot in general be combined with enough external two-slot swaps. In $2n$ slots it occupies $\binom n2$ two-wire positions, leaving at most $2n\lfloor n/2\rfloor-\binom n2$ positions. A reversed permutation would need another $2\binom n2$ in this restricted construction, too many for $n\ge4$. This is a barrier to the schedule only. In fact the reversed permutation is easy for the two-pass construction of [T]. As a remaining example for the two tests here, take $p=(1,n,n-1,\ldots,2)$ with even $n\ge 8$. Its tail is an indecomposable reversed block exceeding the allowance, and it has more than three inversions. These sufficient tests do not address general permutations in the original question.

See [check.py](check.py) for binary arithmetic and physical schedules. The proof uses no finite-size extrapolation.

## References

- [G] T. Goubault de Brugière, A. Javadi-Abhari, T. Cam and S. Martiel, [Shallow Cliffords and stabilizer states on the line](https://arxiv.org/abs/2612.39560), §§3 and 5. We use the pivot comparison mechanism. The one-direction phase proof and the two sorting windows are given above.
- [T] D. Titov, [#16988, fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/558de277a906f5b47caa9be17999fe657c488142/pc-91656/proof.md), §§2–4 and 6.
- [Q] Q. Qian, [#17414, fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/bd774a735ead2a792bbc80407caad40234e06ae8/problems/quantum-information/PC-091656-labelled-path-through-six/submission/solution.md), two-pass coverings through six wires.
- [Fixed-label formulation and conventions](https://github.com/lean4human/L4H-20261227-145046-CCC1-FixedOutputCliffordSynthesisDepthFiveTimesWires).

