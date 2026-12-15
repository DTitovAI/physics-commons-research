# A sharp face-state threshold for stabilizer trees with two-qubit inputs at the joins

Denis Titov · Independent researcher

## 1. Architecture and statement

Put $a=\sqrt 7$, $t=1/a$ and $r_*=\sqrt{3/7}$. A face state has Bloch vector $r(1,1,1)/\sqrt3$ up to Clifford transformations. Let $K_1$ be the convex hull of the six Pauli poles and all eight signed corners $(\pm t,\pm t,\pm t)$.

**Tree theorem.** Start with independent single-qubit states in $K_1$ at the leaves of a finite binary tree. A nonfinal join takes two disjoint registers of at most three qubits each, at least one with at most two qubits, and retains at most three. At the root allow even three plus three and output one qubit. At every vertex allow arbitrary postselected stabilizer operations, including stabilizer ancillas, discards and Cliffords. Every positive-probability output belongs to $K_1$. This also allows conditioned classical histories and mixtures, provided that for a fixed fine-grained history the two input branches have disjoint resources with no additional quantum link. A leaf block of up to six independent inputs can also be processed jointly down to at most three.

Every signed face overlap is consequently at most $r_*$ in Bloch units. For a round to improve the benchmark threshold to any $r_0<r_*$, its output after the face twirl at $r=r_*$ must strictly improve on $r_*$. The theorem rules this out for this architecture at **any** input count. For the 29-input question this is a partial exclusion. It provides no global optimum for unrestricted codes.

**Sharpness.** The five-qubit protocol of [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0403025) lies in the class. Split into three and two at the root. With input coordinates $u=r/\sqrt3$, the positive stabilizers $XZZXI,IXZZX,XIXZZ,ZXIXZ$ give denominator $1+15u^4$ and the three logical all-equal Pauli numerators $6u^5-10u^3$. These signs follow from multiplying the 16 stabilizers by the three logical Paulis, see [five.py](five.py). The all-negative face can be rotated to the positive one by a Clifford (a signed odd permutation). The gain in each aligned coordinate is
$$
\frac{u(7u^2-1)(1-3u^2)}{1+15u^4}.
$$
It is positive exactly above $r_*$ within $0<r<1$, and the positive success probability is $(1+15u^4)/16$. Monotone iteration above the threshold tends to one. The endpoint is an infimum.

## 2. Reductions and invariant sets

Refine any discarded qubits by Pauli measurement and fix all outcomes. A nonzero branch has a stabilizer Choi vector. With $m$ inputs and $k$ outputs its Schmidt rank is $2^d$, $d\le\min(m,k)$. Tracing the stabilizer projector over the outputs shows that the input-only signed checks have dimension $m-d$ (input transposition just changes signs). Diagonalize those checks and likewise on the outputs by Cliffords. The stabilizer on the remaining $d+d$ qubits projects bijectively to either Pauli space, hence specifies a symplectic isomorphism by commutation. Undo it by a Clifford and fix signs to get Bell pairs. Thus any independent subset of input checks can be performed first and decoded, with the remaining checks transported to the new logical space. Padding the output with poles and a final Clifford suffices. An input pole can be contracted as a free ancilla before applying this argument. Conditioning reweights convex decompositions with nonnegative probabilities, so checking generators suffices throughout.

For $m=2,3$ let $B_m$ be the convex hull of Clifford images of products of $m$ listed generators of $K_1$. Set $K_2=B_2$. For three qubits use Hermitian Paulis $P_i$ with labels $i=x+8z$, $P_i=\mathrm{i}^{|x\land z|}X^x Z^z$, and phases $P_iP_j=\mathrm{i}^{f(i,j)}P_{i\oplus j}$. A Pauli vector $v$ gives expectations $v_i/v_0$.

The seven full-input vectors used below are as follows.

* State 0 is the triple positive corner with vector $v_i=a^{3-|x\lor z|}$.
* Write $v[p,s]$ for appending the positive corner and measuring $P_p\otimes Z$ with sign $s$. States 1 to 5 are $A=0[56,+]$, $B=0[56,-]$, $C=A[7,+]$, $D=A[25,+]$, $E=C[25,+]$. Here 0 denotes the starting state.
* State 6, denoted $G$, is obtained from $A$ and two positive corners by the joint checks of Section 4 with $(p,q)=(1,48)$, fresh axes $XX,ZZ$, both signs positive. In the specified integer convention divide the resulting vector by eight, which is checked exactly.

Set $K_3$ equal to the convex hull of $B_3$ and all three-qubit Clifford images of states 1 through 6. No claim of minimality of this generating list is needed. Earlier work used only states 0 through 5 in the full-input tests. The new generator allows the proof to close after admitting two fresh qubits together.

## 3. Reductions and a single extra qubit

A two-to-one check on two corners can be reduced by local cycles to $ZZ$ or a one-site check. The latter leaves the other corner. The former gives absolute coordinates $(a/4,1/4,0)$ or $(1/3,0,0)$ up to permutation, by evaluating the check and logical Paulis. Both lie in the stabilizer octahedron. Poles can be absorbed as above. Thus a reduction of $K_2$ lies in $K_1$.

On a three-qubit register any nontrivial signed check gives a two-qubit vector in $K_2$. This finite assertion is checked for all $7\cdot126=882$ signed projections in [proofcheck3.py](proofcheck3.py) and [check.py](check.py). The logical frame is chosen in the centralizer modulo the check, and its multiplication table is checked. A product generator with a pole reduces to the two-input case, including padding.

For a three-qubit state and one added corner, an old-only check reduces to $K_2$ and appends a corner. Otherwise cycle the measured fresh axis to $Z$. The logical Paulis are $P_j\otimes X^{f(p,j)\bmod 2}$. The two terms of the projector give, for $h=f(p,j)$,
$$
 v'_j=\begin{cases}
 a v_j+s(1-h)v_{p\oplus j},&h=0,2,\\
 v_j+s(h-2)v_{p\oplus j},&h=1,3 .
 \end{cases}
$$
When $p=0$ the register is unchanged. For state 0 all other cases reduce by cycling axes and permuting sites to $p=8,24,56$. The first two have direct convex certificates and the last gives states 1 and 2. For states 1 through 5 the earlier 630 transitions are rechecked. The 126 transitions for $G$ are covered with the new data. This proves the four-to-three rule. Reductions to fewer qubits can always follow it.

## 4. A joint two-qubit input

Absorb both registers' initial Cliffords into the operation. By convexity the smaller register supplies two independent poles or corners. Poles reduce the input size. The remaining case is one of seven registers and two positive corners. At least two independent input checks are available. Choose two and restrict their binary span to the fresh sites.

If a nonzero combination omits a fresh site, project it on the other four qubits first and then apply the four-to-three rule again. If a nonzero combination is supported entirely on the two fresh sites, first reduce them to one. Otherwise both single-site restrictions are injective. Consequently at each fresh site the two checks have distinct nonidentity letters. They anticommute locally, hence commute as a pair of two-qubit operators. The old parts must commute and be independent.

Choose the unique basis of old labels with $0<p<q<p\oplus q$. Cycling the local axes on each fresh corner takes the first fresh check to $U=X_1 X_2$. The second has the form $V=V_1 V_2$, with $(V_1,V_2)=(Z,Z),(Z,Y),(Y,Y)$ up to swapping the two identical inputs. Both signs $s,h$ are free. This gives 315 old planes, three orientations and four joint syndromes per input vector.

For each old label $k$ take the logical observable
$$
 P_k\otimes L_k,\qquad L_k=(V_1)^{f(k,p)\bmod 2}\otimes X^{f(k,q)\bmod 2}.
$$
The two fresh correcting factors commute, so this lift obeys the old multiplication table and commutes with both checks. It gives the full logical algebra on the eight-dimensional projected space. In particular the first correcting axis for the last orientation is $Y$. Denote the two signed checks without their signs by $S=P_p\otimes U$, $H=P_q\otimes V$. Expand
$$
 (I+sS)(I+hH)(P_k\otimes L_k)
$$
in the product input. For each term multiply the old vector entry by $7,a,1$ according as the resulting fresh Pauli has weight zero, one or two. Include all multiplication phases. This uses one common scale and gives the unnormalized vector implemented by [step.py](step.py). [direct.py](direct.py) checks every entry of all 26460 outputs by explicit complex projectors as a separate numerical diagnostic. The exact certificate below proves membership.

This settles all allowed nonfinal joins. For smaller input sizes use padding, a Clifford and the reduction rules. The case of an arbitrary $K_3$ on **both** input legs of a nonfinal join is outside this proof.

## 5. How the certificates prove closure

The finite proof uses the following columns.

* Choose three mutually orthogonal nondegenerate Pauli planes. In each, the three nonzero labels serve as local axes. For products of poles or corners, the coefficient at a sum of labels is the product of the three chosen single-site coefficients times the multiplication sign of the three commuting Paulis. Choices of local order and signs give the same set because all signed corners and poles are available. This enumerates Clifford products. [basis.cpp](basis.cpp) uses 1120 decompositions and sorts 665240 distinct vectors. Token magnitudes 1 through 4 encode $1,t,t^2,t^3$ respectively, with sign, and zeros stay zero. [reduce3.py](reduce3.py) makes the analogous 940 two-site vectors. The three-site check also allows the 126 single-Pauli axes, uniform mixtures of stabilizer states.
* Multiply each column by $7a$. For an output $v$ the stored certificate consists of a positive denominator $b$ and triples encoding column indices and nonnegative weights $w_i$ in $\mathbb Z[\sqrt7]$. [algebra3.py](algebra3.py) checks all nonidentity coordinates of $bv=\sum_i w_i V_i$ and checks $bv_0\ge\sum_i w_i(V_i)_0$. Positive slack is the maximally mixed state under normalization. All comparisons use signs and integer squares. Floating point searches supply candidates only.
* A signed permutation used to identify outputs is reconstructed from images of the six basis labels. The verifier checks bijectivity and the signed multiplication rule against each generator on every label. This proves it is induced by a Clifford, since it gives a canonical family of Pauli pairs with the specified signs. The verifier also checks the equality of normalized coordinates by cross multiplication. A null convex certificate is accepted only with a verified Clifford map to a listed state or an identical defining path in the earlier transition table.

The three blocks of new certificates contain 15120 old-state branches for $ZZ,ZY$, then 126 single-input branches and 2520 double-input branches for $G$, then all 8820 $YY$ branches. They use respectively 3079, 1080 and 523 additional representative vectors. Three cases in the first block map to states 4, 3 and 6. The last block can refer to representatives in all three blocks. Full input lists are generated by the verifier, independently of the choice of representatives. An additional 126 covers verify the reductions of $G$ to two qubits. The older data tables are included for a standalone replay.

## 6. Final join

With six input qubits and a nonconstant one-qubit output, there are five independent input checks. If any is local to one register, perform it first and use the just-proved three-plus-two rule followed by reductions. Product terms with a pole are handled by removing it. For the remaining seven-by-seven full-input tests, the following Bell calculation is included to make the argument reproducible.

The five-dimensional check space projects injectively to a hyperplane on each side. The induced isomorphism preserves the symplectic form. It extends to the ambient spaces by picking one vector outside the first hyperplane and realizing its pairings with that hyperplane on the second side. Nondegeneracy gives such a vector, and pairing with the one-dimensional radical ensures it is outside the second hyperplane. The full graph of this extension has a maximally entangled stabilizer eigenbasis. Up to a relative Clifford this is the Bell basis $|L\rangle=(P_L\otimes I)|\Phi\rangle$ with $|\Phi\rangle=8^{-1/2}\sum_i |i,i\rangle$. A character of the original checks has two extensions, hence picks two Bell labels. A distinguishing Bell check acts as logical $Z$ and a translating Pauli acts as logical $X$ or $Y$ up to sign. Its interchange phase is a fourth root of unity. All logical Cliffords preserve the output test.

For input vectors $u,v$ and a frame $F$, set $b_i=\epsilon_i(-1)^{|x_i\land z_i|}v_{Fi}$ for lift sign $\epsilon_i$ and the Pauli transpose sign. Moving one factor through the maximally entangled vector gives diagonal and off-diagonal entries, up to a common positive scale and a fourth root of unity on the latter,
$$
 D_L=\sum_i(-1)^{[L,i]}u_i b_i,\quad
 H_{L,K}=\sum_i(-1)^{[L,i]}\mathrm{i}^{f(i,K)}u_i b_{i\oplus K}.
$$
Here $K\ne0$ is the label difference and $[L,i]$ denotes binary symplectic pairing. Indeed only equal Pauli indices survive the trace in a diagonal entry. In the off-diagonal entry they differ by $K$ and multiplying by $P_K$ contributes the displayed phase. The Walsh calculation identifies characters by exchanging the two three-bit masks.

Put $D=D_L+D_{L\oplus K}$, $x=2|\Re H|$, $y=2|\Im H|$, $z=|D_L-D_{L\oplus K}|$, $m=\min(x,y,z)$. The exact tests are
$$
 D>0,\qquad a(x+y+z)\le3D,\qquad x+y+z+(a-3)m\le D .
$$
The last gives membership in $K_1$. Use weight $am/D$ of the matching corner, then the residual coordinates as pole weights, and fill any slack with the mixed state.

[bridge.cpp](bridge.cpp) assigns independent images of a Pauli basis preserving all pairings. It enumerates 1451520 symplectic frames. A different lift changes only a Pauli character, permuting Bell labels and rotating the off-diagonal by fourth roots of unity. For each input, candidate symmetries are kept only if a lift followed by a character actually preserves every coefficient. The seven symmetry counts are 162, 24, 24, 24, 6, 2 and 4. A frame is skipped only when composing with such symmetries on both sides yields a smaller frame. Descent terminates. Across 28 unordered pairs this leaves 1071052 frames, each tested on all 2016 label pairs. [The exact run](frames.txt) gives 2159240832 tests and no violation. Among these, the seven pairs involving $G$ account for 786981888 tests. There is no equality in this nonlocal part. Ratios in the output are diagnostics only.

The coefficients of either input in the integer basis are bounded by 364 and 64. Product bounds are 161168 and 46592. The Walsh sums have length 64. Summing all three absolute coordinates costs at most 384 product bounds and multiplying by $a$ interchanges coefficients with one factor of seven. The test expressions fit signed 32-bit components and the squared comparisons use signed 64-bit arithmetic. The replay enables signed overflow checks. [independent.py](independent.py) evaluates one reported maximizing frame for each pair by complex matrices, including 56448 label pairs. This diagnostic supplements the integer coverage proof.

## 7. Six independent inputs in one operation

Choose three independent commuting checks and identify combinations with $\mathbb F_2^3$. If restriction to some site has rank at most one, two independent checks omit it. Process those on the other five independent inputs to three qubits first, then include the omitted input. Otherwise each restriction has rank two. Let its two row vectors be $x_j,z_j$. The binary cross product $k_j=x_j\times z_j$ spans its kernel. Pairwise commutation of the three checks says that the three sums of two-by-two minors vanish, precisely $\bigoplus_j k_j=0$. Six distinct nonzero three-bit vectors cannot sum to zero since all seven together do. Two kernels coincide. Their common nonzero check is supported on at most four sites. Process those four to three by one check, and append the remaining two through Section 4. Further checks and padding are covered. This argument uses independence at the start of the block.

## 8. A graph criterion strictly beyond linear layouts

Take a pure stabilizer Choi graph including the output. Partition the inputs recursively into a binary tree. For an input cluster let its width be the binary rank of the adjacency matrix from the cluster to its complement, including the output. Require width at most three for each child, and at least one child of width at most two at every join except the last.

For a cut of rank $d$, the graph cross-phase matrix has $2^d$ distinct orthogonal row characters. Its Schmidt rank is therefore $2^d$. The support on each cluster is a stabilizer code and is contained in the tensor product of its two child supports, by partial tracing. Clifford encoding into these supports gives a stabilizer isometry from a parent register to its two children after decoding both child supports. Contracting upwards uses the adjoint with the Choi transpose convention, or equivalently conjugates the encoders. Complex conjugation preserves the allowed stabilizer maps and the sets generated from independent inputs. At the root the remaining tensor maps to the output. The tree theorem applies. Only the circuit argument requires the invariant sets, so conjugation invariance of a separate exceptional orbit need not be assumed.

For a strict separation use the following symmetric adjacency row masks in order, bit zero first, last vertex the output.
~~~
31430 73497 91601 91602 91598 108992 119613 108861 46334
91203 47902 46243 52547 36797 103005 32224 17150
~~~
All even prefix cuts have rank at most three. Process consecutive pairs and keep the accumulated prefix. A two-vertex cluster automatically has width at most two. In contrast, from the empty set extend every reachable set by one vertex whenever the resulting cut has rank at most three. The counts through size nine are $17,136,680,65,19,17,5,2,0$. Thus **no** ordering, including arbitrary placement of the output, has linear rank-width at most three. [graph.py](graph.py) verifies this by binary elimination. The graph has a nonisolated output, so its Choi vector has full one-qubit output rank. The separation concerns the structural width criteria. Another exclusion could still cover the same code.
