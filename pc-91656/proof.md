# A fixed-output depth bound of 19n/4 for all but an exponentially small fraction of Cliffords

Denis Titov (DTitovAI) · PC-91656 · Partial result

## 1. Result and comparison

Let $D(C)$ be the minimum CNOT depth on the labelled path of the question. For a uniform Clifford modulo global phase on $n$ qubits, there are absolute $K,c>0$ such that

$$
\Pr\{D(C)>19n/4\}\le K e^{-cn}.
$$

The construction is deterministic once ties are fixed. It uses exactly the given wires, nearest-neighbour CNOTs and local Cliffords. It also gives a sufficient test on an individual input. If $L$ is the maximum number of marked boxes on a dependency path defined below and $h$ the displacement of its flag permutation, then

$$
D(C)\le 4n+L+\min(n,2h).
\tag{1}
$$

In particular $L+2h\le n$ suffices for the requested $5n$. This leaves the worst-case question open. A failure of this test is no lower bound on $D$.

The starting point is the two crossing networks and residual circuit of [Goubault de Brugière, Javadi-Abhari, Cam and Martiel, §§3 and 5](https://arxiv.org/abs/2612.39560), with worst-case $6n$ and $5n$ up to permutation. Their Figure 7 gives numerical observations. We use their Theorem 2 for phase absorption in the second network. The new features here are the joint accounting for the input phases and the linear crossing choices in the first network, interleaving boxes according to their actual costs, and a tail bound for the resulting depth including routing. The [fixed-output statement](https://github.com/lean4human/L4H-20261227-145046-CCC1-FixedOutputCliffordSynthesisDepthFiveTimesWires) counts that routing.

## 2. A chart chosen before sampling the linear part

Use column labels $(x,z)$ for Paulis over $\mathbb F_2$. Write $Z$ for the vertical Lagrangian. In this section $C Z$ denotes its image under the given Clifford. Work modulo Paulis, which are free locally. The conjugation action preserves the symplectic form. Its kernel modulo scalars consists of Paulis, since one can correct the signs on generators by a Pauli and a matrix commuting with all generators is scalar. Set
$$
D_A(x,z)=(x,z+Ax),\qquad L_M(x,z)=(Mx,M^{-T}z).
$$
Here $A$ is symmetric, giving single-qubit phases on the diagonal and CZs off it. Let $H$ interchange $x,z$ on all wires.

For any $C$ choose **solely from** $C Z$ a layer $H_I$ interchanging some $x_i,z_i$ so that $H_I C Z$ is a graph over the horizontal. Indeed, choose pivot rows $P$ of the horizontal projection of $C Z$. The vertical kernel of this projection is its horizontal image's annihilator by isotropy and dimension. Its restriction to $P^c$ is invertible, so exchanging on $P^c$ works. The graph has a symmetric matrix $B$. Then, with products acting right to left,
$$
H_I C = D_B L_M H D_A .
\tag{2}
$$
In fact $D_B^{-1}H_I C$ maps $(0,z)$ to $(Mz,0)$ for an invertible $M$. Dividing out $L_M H$ on the left leaves a symplectic map fixing $Z$ pointwise, necessarily $D_A$. Conversely every such $M,A$ gives an element in this fibre, with equal numbers of Pauli lifts. Conditional on $C Z$, the choices $M,A$ are therefore independent uniform on the general linear group and the symmetric matrices. No randomness of $B$ is needed.

## 3. Residual sorting and a uniform triangular remainder

Write $J$ for reversal, $U$ for the upper unitriangular group and $m=\binom n2$. Use the Bruhat labels $p_i$ of $MJ\in U P U$, with $P_{i,p_i}=1$. Equivalently use Gaussian elimination, scanning rows from bottom to top and reducing by the rows below, with leftmost available pivot. The labels describe the flag of successive bottom row spaces. They are invariant under right multiplication by $U$.

Sort the labels into **decreasing** order by odd-even transposition, applying a downward CNOT (add row $i$ to row $i+1$) only on increasing pairs. Indeed, modulo rows below both, if the two pivot columns are $a<b$, adding the upper row to the lower gives the latter pivot $a$, leaving pivot $b$ for the upper. All other flag spaces are unchanged. Call this matrix of operations $R$. With $h=\max_i|p_i-(n+1-i)|$, the depth is at most $\min(n,2h)$. For each threshold replace the labels by their binary ranks across that threshold. Every possible error lies in an interval of length at most $2h$ around the cut and the exterior binary entries are already final. An alternating odd-even transposition network sorts a binary interval of length $k$ in $k$ steps for either starting parity. For example the full unconditional swaps on $k$ wires in these $k$ steps reverse the wires (each travels to an end, waits a step and reverses direction). This is a reduced word of length $\binom k2$ for reversal, hence a sorting network by the adjacent comparator braid and commutation identities, or the standard odd-even sorting theorem. Sorting every threshold suffices.

Apply another $n$-row odd-even network to $RMJ$ to sort its reversed labels into increasing order. Now every pair compared has inverted labels $a>b$. The reduced lower row has pivot $b$, and the upper row modulo deeper rows has a definite bit there, 0 or 1. Choose the new lower row to be the upper row plus that bit times the lower, so its pivot becomes $a$. Choose the new upper row so that the box is one of
$$
\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
\begin{pmatrix}1&1\\1&0\end{pmatrix}.
$$
Precisely, the bit is computed after eliminating the deeper pivots in both rows. This decision is equivalently which prospective lower row has pivot $a$ in the quotient. It is invariant under common right multiplication by $U$, since the first available pivot of any enlarged flag space is invariant. Call the network $T$. Then
$$
TRMJ=U_0\in U,\qquad M=R^{-1}T^{-1}U_0 J.
$$
For uniform $MJ$, multiplication on the right by any $U'$ in $U$ preserves $R,T$ and changes $U_0$ to $U_0U'$. Consequently $U_0$ is conditionally uniform given $R,T$. This argument does not presume that the sorting decisions are independent.

The flag law is also explicit. The cell $UPU$ has size $2^{m+\operatorname{inv}(p)}$, by counting the intersection $U\cap PUP^{-1}$, which has one free parameter per noninversion. Thus $\pi_i=n+1-p_i$ has weight proportional to $2^{-\operatorname{inv}(\pi)}$. The counts of smaller entries to the right have the truncated geometric laws with weights $2^{-j}$ on $0,\ldots,n-i$, by the inversion code bijection. The analogous larger-to-the-left counts have the reversed law by reversing positions and values. Their difference is $\pi_i-i$. A union bound gives
$$
\Pr(h\ge k)\le 2n\,2^{-k},\qquad k\ge1.
\tag{3}
$$

## 4. Marking only genuinely expensive crossings

Move $L_{U_0J}$ through $H$ to obtain $H L_{U_0^{-T}J}$. Move $D_B$ inward through $L_{R^{-1}}$, which just changes its symmetric matrix by congruence. The chronological order is now

1. $D_A$ followed by $L_{U_0^{-T}J}$,
2. full $H$,
3. $L_{T^{-1}}$ followed by the changed diagonal Clifford,
4. $L_{R^{-1}}$ and the output Hadamards.

Step 3 costs $2n$ or less by Theorem 2 of the cited paper. Inverting the network exchanges the two displayed box types and reverses the row order. A reflected or time-reversed odd-even pattern has the same absorption property (reverse the circuit to exchange input and output phases).

Here is a direct treatment of step 1. Write $U_0^{-T}J=JV$ with $V$ upper unitriangular. In a reversal network label the strands by their **input** positions, ignoring additions. At their unique meeting, $i<j$, optionally add strand $j$ to strand $i$ and exchange the wires. Relative to the strands this implements an ordered product of $I+b_{ij}e_{ij}$. Its $(i,j)$ entry is $b_{ij}$ plus a polynomial in bits for strictly shorter intervals, by expanding the product along strictly increasing index chains. Hence the choices are unique for each $V$. The map from $U_0$ to $V=J U_0^{-T}J$ is a bijection of $U$, and for uniform $V$ the $b_{ij}$ are independent fair bits.

Before the same crossing let $v_i,v_j$ denote the two current linear forms on the input. They are $x_i,x_j$ plus terms of strictly larger respective indices. The off-diagonal parts of $v_i v_j$ are a basis of square-free quadratic coefficients over $\mathbb F_2$. In lexicographic order their leading pairs are $(i,j)$, with diagonal squares absorbed as linear terms. Thus arbitrary input CZ phases can be placed as CZ flags $d_{ij}$ at the crossings, with only local input corrections. In detail, the sign of a CZ is $(-1)^{v_i v_j}$, so the relevant basis change is binary even when the remaining local phases include $i$. Conditional on the whole linear circuit and the chosen chart, the $d_{ij}$ are independent fair bits because the off-diagonal part of $A$ is uniform. The two bit families are independent.

A swap with an addition costs two CNOTs, with or without a CZ. The latter phase can be obtained by $S$ on both inputs and $S^\dagger$ on the XOR output since $x+y-(x\mathbin{\oplus}y)=2xy$. A plain swap with a CZ also costs two: sandwich a CNOT by Hadamards on its target to obtain CZ and commute the final Hadamard through the swap to the opposite wire. The remaining swap times CNOT is a swap with addition. **Mark a box exactly when $b_{ij}=d_{ij}=0$**, and use three CNOTs there. These marks are independent with probability $1/4$.

Respect the order on each wire, starting a box as soon as both wires are free. Disjoint boxes commute even with their attached local gates. The finishing time is the largest sum of box durations along a directed path of consecutive uses of a wire. Between successive nonempty rows, an edge has predecessors among the edges immediately to its left and right. Interior wires are busy every row, and a boundary wire idle for one row meets the same edge again, with the skipped dependence already implied through its interior neighbour. For $n\ge3$ every path can consequently be extended to a path through all $n$ rows with edge index changing by $\pm1$. Let $L$ count the maximum marks on such a path. The depth of step 1 is bounded by $2n+L$, proving (1). For $n=2$ take the count on the sole box and for $n=1$ take zero.

## 5. A finite-block exponential estimate

Extend the brickwork sideways and, when necessary, at its end with independent marks. From one position, take six successive steps of size $\pm1$, counting the marks on arrival. For each of the seven possible endpoints $j$ let $M_j$ be the maximum among paths to that endpoint. Define $B=\mathbb E\sum_j 6^{M_j}$. A small exact recursion gives
$$
 B=3201527843343/1073741824,\qquad B^{100}<6^{447}.
$$
Here are details for verification. Start with the single profile $(0)$ of weight 1. At each row replace each profile by the list of maxima of adjacent entries, retaining the old two outside entries as the two extreme values (a singleton is duplicated). Add all zero-one vectors of the new length $k$, multiplying the weight by $3^{k-\#1}$, and collect equal profiles. After six rows sum each weight once per coordinate with value $j$. For $j=0,\ldots,6$ the totals are
$$
\begin{split}
(&8816726900736000,\ 28626014976344064,\ 41798866437144576,\\
 &31550383583133696,\ 12589479927742464,\ 2519957438988288,\ 199360302284800).
\end{split}
$$
Multiply by $6^j$, sum and divide by $4^{27}$ since the six rows have $2+\cdots+7=27$ marks. [The exact implementation](check.py) uses integers throughout this computation.

Pad to $b=\lceil n/6\rceil$ blocks and start one row before the first at any of at most $n+1$ predecessors. Sum the exponential weights over concatenated block endpoints, maximizing within each block. This dominates $6^L$. Fresh rows in the next block give expected multiplier $B$ for **each** previous endpoint regardless of the past. Different endpoints need not be independent. Hence
$$
\Pr\{L>0.748 n\}\le(n+1) B^b 6^{-0.748n}
 \le (n+1) B\,6^{-0.003n}.
$$
By (3) the probability of $h>0.001n$ is at most $2n\,2^{-0.001n}$. Off these two events, (1) gives $D(C)\le(4+0.748+0.002)n$. This proves the stated exponential estimate. The bounds are asymptotic and can be vacuous at small sizes.

## 6. Limit of this argument

Both tails are needed. For example the flag $p_i=i$ is possible, forcing the full residual sort in this procedure, while the right triangular freedom can simultaneously force all the $b$ to vanish and $A=0$ forces all the $d$ to vanish. Thus even among valid inputs there are ones on which this accounting cannot yield $5n$. This does not preclude another decomposition. In particular no worst-case lower bound is inferred from a bad schedule.
