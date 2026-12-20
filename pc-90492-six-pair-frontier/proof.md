# Fixed-input derivation and verification at 90 percent

The main new result is the [full input-quality calculation](continuum.md). This file reproduces the benchmark also reported in [issue 4287](https://github.com/OpenRSI-Foundation/physics-commons/issues/4287).

## Result

Use the class in [PC-90492, proposal 3704](https://github.com/OpenRSI-Foundation/physics-commons/issues/3704). Each of six independent input pairs has Bell probabilities $(27,1,1,1)/30$. With adaptive bilateral conjugate Cliffords, bilateral computational measurements, Pauli frames, discard, abort and shared randomness, the maximum success probability subject to $J\ge 99P/100$ is

$$P_*=\frac{74214119408}{78750984375}=0.942389736420\ldots,\qquad
J_*=\frac{204088828372}{218752734375}=\frac{99}{100}P_*.$$

Here $J$ is the joint success and target overlap. The proof uses finite integer enumeration. Sections 1–3 give the reduction and the full upper calculation, Section 4 gives a second, scalar calculation and Sections 5–6 explain how to implement and verify the witnesses. The files are part of the proof.

## 1. What survives a measured pair

Label the tensor Bell basis by $e\in V=\mathbf F_2^{12}$, acting by the Pauli on Bob's half of a maximally entangled state. Digit $i$ of the base-four word, starting at the low end, is $x_i+2z_i$ for $X^{x_i}Z^{z_i}$. Ignore scalar phases. Put

$$[e,h]=x(e)\cdot z(h)+z(e)\cdot x(h)\pmod 2,\quad
D=30^6=729000000,\qquad w(e)=27^{\#\{i:e_i=0\}}.$$

Input probabilities are $w(e)/D$. The conjugate bilateral operation fixes the ideal state and conjugates Bob's Pauli by the conjugate Clifford. It acts by a symplectic transformation. Every symplectic transformation is available. One elementary proof chooses the joint eigenbasis of the proposed commuting $Z$ images, starting from their all-positive vector and applying products of the proposed $X$ images with Hermitian phases. Independence gives rank one for the initial projector by the Pauli trace rule. The resulting unitary carries the generators to the desired Paulis. Its complex conjugate can be used by Alice.

Suppose a pair is measured in the computational basis. For a fixed label its two results are $(a,a+x)$ with $a$ a fresh fair bit independent of the label. The other pairs stay in the corresponding product of Bell states. Thus comparison reads the bracket against the pulled-back $Z$ and discarding forgets its phase coordinate. Conditional local Paulis add known offsets, which are tracked classically and subtracted when interpreting a comparison. No decision is lost by allowing classical coins to simulate all the fair bits. Several simultaneous measurements may be serialized in the same frame, ignoring intermediate results where required. If the tree ends early, an accepted branch may measure every other remaining pair while ignoring the new bits. This preserves the average state on its chosen output. Aborting can likewise be delayed. Hence it suffices to analyze five successive checks, keeping one pair. This reduction uses no fresh quantum systems.

Let $h_1,\ldots,h_k$ be the independent mutually orthogonal checks already used on a fixed path, $S$ their span, and $b_j=[e,h_j]$ the comparisons in the original frame. The current labels form the affine set

$$A=\{e:[e,h_j]=b_j\text{ for }1\le j\le k\}/S$$

with difference space $S^\perp/S$. Each label carries the **sum** of original weights in its coset. The quotient is nondegenerate symplectic of dimension $2(6-k)$ because the radical of $S^\perp$ is $S$. This description is true initially. Given it, the next measured $Z$ can be any nonzero class $g$ in that quotient. Indeed choose its partner with bracket one, then a symplectic basis of the orthogonal complement. The preceding implementation realizes this frame. For a chosen lift $h$ of $g$, split by $[e,h]$, and within each side combine $e$ and $e+h$, adding their weights. This gives precisely the same description with $S$ enlarged by $h$. Changing lifts only interchanges the known names of the outcomes. Any other basis choice on the retained pairs amounts to a symplectic relabeling and a known translation. Induction gives both inclusions between the reduced decisions and the physical possibilities, with the harmless allowance of output frame relabeling. For one final pair, even an arbitrary such relabeling cannot improve on targeting its heaviest Pauli by a correction.

## 2. Upper boundary recursion

Use counts $p=DP$, $j=DJ$ throughout, including at subtrees. A subtree uses the original mass arriving there, without conditional normalization. For a table $A$ write $H(A)$ for the upper graph at each $p$ in the convex hull of its achievable counts. If four labels remain, it is the segment from $(0,0)$ to $(\sum w,\max w)$. At any earlier stage,

$$H(A)=\operatorname{upper\,conv}\bigcup_{g\ne0}
 \big(H(A_{g,0})+H(A_{g,1})\big).$$

Addition is Minkowski addition of the two branch possibilities. Their policies can be chosen separately. Convexifying commutes with taking sums and shared randomness realizes the hull. It is safe to drop inferior $j$ at fixed $p$ since all future operations add branch contributions and require only a lower bound on $j$. This also explains why there is no leaf-by-leaf fidelity cutoff.

For a support slope $z$, maximizing $j-zp$ selects a vertex or an edge of each child. As $z$ decreases their edges are traversed in decreasing order of slope. Thus merging the two slope lists, adding both displacements on a tie, implements the upper sum. Sorting the pooled points by increasing $p$, taking the highest $j$ at ties and removing non-clockwise turns implements the upper hull, retaining its endpoints. This proves the recursion used by [frontier.cpp](frontier.cpp). All its comparisons are integer operations.

## 3. Finite enumeration and its equivalences

The root array has representatives $e[i]=i$. The invariant is that the list is an affine linear parametrization in the binary index, with one representative per class. For every $u=1,\ldots,|A|-1$ use $h=e[0]+e[u]$. The two indices $i,i\mathbin{\rm xor}u$ differ by $h$. Keep the smaller index and combine their weights. The smaller-index test fixes the highest set bit of $u$ to zero in $i$. The comparison then imposes one independent affine equation. It is independent since the bracket functional is nonzero and vanishes on $u$. Increasing numerical order on the surviving indices again gives affine binary coordinates. To see this, solve for the lowest available bit participating in that equation in terms of the higher free bits. The largest differing free bit determines the order. This proves the array invariant and the exhaustive range of the loop.

Only depths $k\le3$ use memoization. In the $k$-row check matrix there are two binary columns $x_i,z_i$ at site $i$. Local symplectic operations permute the three nonzero Pauli symbols freely and preserve the initial weight. Two such pairs of columns are equivalent exactly when they span the same subspace of $\mathbf F_2^k$. In rank two this is a change of basis. In rank one it is transitivity on the three nonzero binary coefficient pairs. Rank zero is immediate. The site code marks the nonzero members of $\{0,x_i,z_i,x_i+z_i\}$ by their bit positions. Sorting six codes permits all permutations of the six equal-prior sites.

For each invertible check basis change $T$ use the columns $Tx_i,Tz_i$ and syndrome $Tb$ together. Keep the least encoding of the transformed syndrome followed by the six sorted bytes. The transformations are generated by extending a linearly independent list of images one vector at a time, giving respectively $1,1,6,168$ choices at depths zero through three. Equality of keys at the same depth implies an actual prior-preserving symplectic symmetry and a change of check basis. They identify the affine constraints, forgotten directions and available continuations. Only the value is reused. No witness in a different frame is transplanted.

The following are the counts from the solve pass in [policies.txt](policies.txt). Beyond the memoized depths these count calls.

| Previous checks | Tables evaluated | Splits |
|---:|---:|---:|
|0|1|4095|
|1|12|12276|
|2|99|25245|
|3|542|34146|
|4|68292|1024380|
|5|2048760|0|

Every mass is at most $D$. The absolute value of a two-product cross difference is at most $2D^2<2^{63}$. Site keys fit in 51 bits. The root has eleven upper vertices. The adjacent ones straddling the fidelity line are

$$A=(679704704,674782528),\qquad B=(688746304,681410720).$$

In particular their edge, with slope $207131/282550$, supports the whole hull.

## 4. Direct upper certificate, independent of the polygon

One can check just the needed support using [dual.cpp](dual.cpp). Put $\alpha=282550,\ \beta=207131$. On a final four-entry table return

$$V(w)=\max(0,\alpha\max w-\beta\sum w).$$

At $m>1$ remaining pairs loop through every nonzero Pauli $g$ in the **current** $2m$-bit frame. Choose a coordinate vector $h$ with bracket one against $g$. Complete $g,h$ by successive orthogonal projections of coordinate vectors to a basis of the remaining space, pairing each nonzero residual with a projected anticommuting vector. The projection off a symplectic pair $a,b$ maps $v$ to $v+[v,a]b+[v,b]a$. The code checks every bracket in this basis. Write $R$ for the embedding from the remaining basis. Form

$$w_t(x)=w(Rx+t h)+w(Rx+t h+g),\qquad t=0,1.$$

Maximize $V(w_0)+V(w_1)$ over $g$. This computes exactly the support by induction, using only the physical split in Section 1. It never reads the polygon or tree file. The current frame is lifted along the successive embeddings to record the original checks. Earlier $t h$ terms are orthogonal to all later checks, so the saved bits are the original brackets. The memoization here keeps check order and bits fixed. It renames nonzero symbols at each site in order of first use and sorts the resulting six strings. Equal keys use just site permutations and permutations of nonzero symbols per site, a subgroup of the symmetries proved above. A site string has at most three base-four digits. The counts of stored keys at $m=6,5,4,3$ are $1,12,384,19824$. At $m=2$ it tries all 15 checks directly. The integer magnitudes are bounded by $(\alpha+\beta)D$ for the support arithmetic in 64 bits, and the weight sums fit signed 32 bits.

Both computations give the global bound

$$282550 j-207131p\le 49871888242176.$$

For a convex mixture the same inequality holds in expectation. Substituting $j\ge .99p$ gives the claimed upper bound on $P=p/D$, since $.99\alpha-\beta>0$.

## 5. A physical tree description for every leaf

[policies.txt](policies.txt) includes a row for each of the 32 syndrome leaves of each tree, with fields

    leaf tag path h1 h2 h3 h4 h5 X Z C keep w0 w1 w2 w3

The tag is $-1$ for $A$ and $1$ for $B$. The five-character path gives the comparisons in time order. At a prefix take the next check from any row extending it. The choice is the same for every such row. Interpret its class as the next measured $Z$ in the current quotient, by the frame construction in Section 1. Known offsets from earlier frame choices are removed in translating the raw comparisons into these path bits. More explicitly, if the requested lift differs from the lift in the current retained frame by $\sum a_i h_i$, add $\sum a_i b_i$ to the physical comparison, plus any known Pauli offset. The row vectors $X,Z$ commute with all five checks and have bracket one. **The two rows after a common four-bit prefix have identical $X,Z$**. They can therefore be chosen as the output axes before the fifth measurement. In the four-dimensional quotient at that point their span is nondegenerate, and the fifth check lies in its two-dimensional orthogonal complement. Choose its partner in that complement. This implements the final frame without a further round.

$C$ is a representative of the selected coset. On the output apply the Pauli shift that makes its label zero, compensating known frame offsets as above. One need not act on removed pairs. The corrected digit of input $e$ is

$$r=[e+C,Z]+2[e+C,X].$$

The flag determines acceptance. For each row the four trailing integers give the exact joint counts, including a hypothetical corrected output even on an aborted path. Its probability is $\sum_r w_r/D$ and its conditional Bell distribution is $w_r/\sum w_r$. For one specified compatible record of the five Alice bits divide the row mass by $32$. The Bob bits are fixed by the comparisons and known offsets. Multiply by the starting tree probability for unconditional masses. Thus the compressed rows specify even the full raw-outcome distribution.

To extract witnesses, recompute choices in the actual frame using the supporting slope. Break ties on the smallest or largest $p$ for the two endpoints. The support and secondary count are additive over children, so a maximizing check with the prescribed endpoint exists at every step. The more direct verification in [check.py](check.py) routes all 4096 original words through each tree and accumulates $w(e)$ in the indicated output digit. It checks the common prefixes, all symplectic constraints, frame availability, all leaf counts and both endpoint totals independently of the extraction.

## 6. Mixing

The endpoint surpluses $100j-99p$ are $187487104$ and $-44812096$. Choose $A$ with probability $100027/518525$ and $B$ with probability $418498/518525$. The surplus vanishes, both endpoints saturate the support, and direct addition divided by $D$ gives the probabilities in the result. The second tree is deliberately below threshold by itself. Requiring every tree or every leaf to meet the threshold would change the problem.

Run **python3 check.py** with a C++17 compiler available as **c++**. The retained output is [checks.txt](checks.txt). This is a computer-assisted finite proof for the stated class only.
