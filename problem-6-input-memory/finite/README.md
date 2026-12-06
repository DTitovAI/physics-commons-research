# A finite closure test through eleven inputs

## Claim and dependency

The [proof in #270](https://github.com/DTitovAI/physics-commons-research/blob/edd0decbb312298946f709d4fee82981f8a140d4/problem-6/proof.md) treated one through nine inputs. The following two sizes require a larger graph classification. Here the representative lists come from [Danielsen's database](https://www.codetables.de/larsed/vncorbits/) based on the [Danielsen–Parker classification](https://arxiv.org/abs/math/0504522). Completeness of that published classification is an input to this result. The code verifies table identity, size and connectivity. It does not regenerate the classification through twelve vertices.

Set $a=\sqrt7$ and $r_*=\sqrt{3/7}$. The polytope $P$ is the convex hull of the six Pauli poles and eight corners $(\pm1,\pm1,\pm1)/\sqrt7$. It is invariant under every positive-probability stabilizer reduction of at most eleven independent single-qubit inputs in $P$ to one qubit. In particular the sharp face threshold for single-wire trees of those reductions is $\sqrt{3/7}$. A single stabilizer code that improves the benchmark threshold therefore requires **at least twelve independent inputs**. This count allows arbitrary stabilizer signs and covers codes with or without a transversal order-three symmetry.

The new tests concern connected pure Choi graphs and all independent assignments of corners. Pure stabilizer input vertices are free preparations, so they reduce the number of corner inputs. Components disjoint from the output contribute only a scalar. For ten and eleven corner inputs every connected case gives an output strictly inside $P$. The induction uses the smaller sizes for disconnected graphs and free input poles. It allows irreducible large blocks.

## Vertex reduction and the smaller sizes

The argument below restates the reduction from #270 for this extended range. All inputs are independent before the selected operation.

For a vector $w$ let $u\ge v\ge w_0$ be the absolute components sorted in decreasing order. The test for membership in $P$ is
$$
 \Phi(w)=u+v+(\sqrt7-2)w_0\le1 .
$$
The polar consists of vectors with infinity norm at most one and one-norm at most $\sqrt7$. Its maximum dot product with $w$ assigns unit weight to the largest two magnitudes and the remaining $\sqrt7-2$ to the third. In particular $\|w\|_1\le3/\sqrt7$ for $w\in P$ by convexity. This bounds the output Bloch length along every twirled face axis by $r_*$.

Fix a classical branch. A product of mixed inputs expands as a mixture of products of extreme points. For a trace-nonincreasing completely positive map the normalized output is the mixture of the normalized outputs with weights reweighted by their success probabilities. Zero-probability terms do not contribute. Pure Pauli poles may be absorbed as free stabilizer preparations. It suffices to check all independent assignments of corner states to any $n\le11$ inputs.

Feed halves of $n$ Bell pairs into the branch. Postselecting Pauli outcomes on a pure stabilizer state preserves the stabilizer property whenever the result is nonzero. Resolve discarded registers by computational basis measurements and refine any classical randomization. Each remaining nonzero Choi vector on the untouched halves and the output is a pure stabilizer state up to scale. Summing over the refinement is a convex mixture after normalization. The Choi contraction uses transposed input densities, a permutation of the eight corners.

Clifford gates on individual inputs or on the output permute the corners and preserve $P$. A pure stabilizer state is locally Clifford equivalent to a graph state. Here is a direct argument. Choose single-site Hadamard swaps maximizing the rank of the binary $X$ block in a generator matrix. With deficient rank one could row-reduce to a nonzero pure $Z$ row. Its support gives a dependence among the corresponding $X$ columns by commutation. Swapping any of those columns for the corresponding $Z$ column increases rank since the latter is nonzero at that row. Thus one can set the $X$ block to identity. Commutation makes the $Z$ block symmetric. Phase gates remove its diagonal and local $Z$ gates correct generator signs. Components of the graph disconnected from the output contribute scalars and may be dropped. A lone output is a stabilizer preparation.

### Generating the small connected graphs

For each $N=n+1$ use connected simple graphs with one vertex reserved for output. Local complementation at a vertex toggles all edges in its neighbourhood. It is implemented on the graph state by a quarter rotation about $X$ there and opposite quarter rotations about $Z$ on the neighbours, as follows by conjugating the graph generators. Only equivalence under the moves used is needed.

The executable starts from a single vertex. At each stage it attaches a new vertex with every nonempty set of old neighbours to each preceding representative. It takes the closure of each new class under local complementation modulo vertex permutations. This covers all connected graphs inductively. Delete a leaf of a spanning tree to obtain a connected predecessor. A sequence of local complementations on retained vertices acts on the induced predecessor exactly as it would without the deleted vertex. Lift the sequence and permutations to the whole graph. Connectivity is preserved, so the transformed extra vertex has a nonempty neighbourhood, which is included in the generation step.

For one through eight inputs the original program [allroots.cpp](allroots.cpp) allows all permutations and then tests **every** output choice in a representative.

For these smaller cases the [earlier source](https://github.com/DTitovAI/physics-commons-research/blob/edd0decbb312298946f709d4fee82981f8a140d4/problem-6/allroots.cpp) is included verbatim. Its canonical labeling procedure refines colors by neighborhood counts, then tries every possible first vertex of a tied class, suppressing only interchangeable twins. Each key is an actual relabeling, so equality of keys can never merge nonisomorphic graphs. The number of connected classes for $n=1,\ldots,8$ inputs is $1,1,2,4,11,26,101,440$. The verification uses the integer contractions below with a fixed root relabeling for each possible output. It exhausts $4^{n-1}$ sign assignments for each root, with the two symmetries specified below. [Recorded counts](through8.txt)

For nine through eleven inputs the replay uses the external representative files. Their graph vertices include one output. The program compares the hashes and row counts with the expected ones before accepting any reports. A connected graph can be processed with any vertex designated as the output. Input permutations, local Clifford operations and sign changes from transposing the input axes are covered because the test treats all assignments of the eight corners. This avoids any assumption that the code has a transversal order-three Clifford.

## Normalization

For $n$ inputs use $N=n+1$ graph vertices and choose any output $r$. Denote the adjacency matrix by $G$. For a binary subset $s$ put $z=Gs$ over the binary field. The local Pauli letter has binary label $(s_i,z_i)$ in the order $I,X,Z,Y$. The generator product sign is $(-1)^{e+|s\land z|/2}$, where $e$ counts edges inside $s$. Commuting the graph generators into $X$-then-$Z$ order gives the edge sign. The number of simultaneous $X,Z$ sites is even.

The generator at an input acts by $X$ there and by $Z$ on its neighbors. It flips that input’s $Z$ sign and preserves the $Z$ signs at all other inputs. The induced Pauli at the output preserves $P$. Thus all input $Z$ signs can be chosen positive. Use $(-1)^{b_i}$ and $(-1)^{b_i+c_i}$ for the remaining $X,Y$ signs. Conjugation by the output generator identifies $b$ modulo the neighborhood of $r$. Complementing all input $c$ is complex conjugation in the computational basis, preserving the test. Each involution acts freely and the two reductions are independent.

Write $a=\sqrt7$. Collect the signed generator terms separately for each output label. A term with $l$ identity letters on the inputs contributes $\pm a^l$ to one of $D,X,Z,Y$. All input corner densities are positive definite, so $D>0$. The test is
$$
\Phi=|X|+|Y|+|Z|+(a-3)\min(|X|,|Y|,|Z|)\le D.
$$
Multiplying any of the three numerator coordinates by a sign is harmless. This is the unnormalized form of the polar inequality in the original proof. Both programs use conservative integer screens below $255/256$ and exact quadratic-integer comparisons in all remaining cases. The screens only discard cases proved to be strictly below that cutoff.

## The simultaneous-output algorithm

[joint.cpp](joint.cpp) takes one full Walsh transform at a time using all $N$ sites. Its exact target is
$$
F(b,c)=\sum_s (-1)^{e+|s\land z|/2+b\cdot s+c\cdot(s\land z)}
                  a^{N-|s\lor z|}.
$$
For each output $r$ take the four values at $b,b+e_r,b+G_r,b+e_r+G_r$, where $G_r$ is its adjacency row. A four-point Hadamard transform gives $4(aD,X,Z,Y)$ up to output signs, since the two new characters are $s_r,z_r$. The term with identity on the output has the one extra factor $a$. Set the $b$ bits at the output and its first neighbor to zero. These representatives cover all cosets because the two shift vectors have independent values on those bits.

The highest $c$ bit is zero. At even $N$ also require even parity. Deleting any output bit and identifying complements then gives a bijection to the reduced input masks. Indeed the kernel would have to be constant off the output, which leaves only zero under these two restrictions. At odd $N$ the program uses the highest-bit rule alone, deliberately testing every reduced mask twice. The implementation visits blocks of $c$ in reflected Gray order and updates the signed coefficients before an ordinary integer Walsh transform.

### Error and range checks

Each coefficient $64a^l$ is rounded to an integer, with error at most $1/2$ verified over the quadratic integers at startup. A transformed entry has error at most $E=2^{N-1}$. Let $f_i$ be the four approximate transformed entries, $S=\sum_i f_i$, and $T=\max_i|4f_i-S|$. The ideal $S$ is $4\cdot64aD$ with error at most $4E$. The ideal $T$ is $4\cdot64(|X|+|Y|+|Z|)$, since the four sign triples and their negatives exhaust all eight. Its error is at most $6E$ by the coefficients $3,-1,-1,-1$.

If $T<\lfloor S/4\rfloor+\lfloor S/8\rfloor-8E$, then the ratio is bounded by $3a/8<255/256$. A flagged case goes to a second screen. Let $x,y,z$ be the absolute values of the three Hadamard differences, each with error at most $4E$ at scale $4\cdot64$. Put
$$
M=1000(x+y+z+12E)-354\min(x,y,z).
$$
Because $a<2.646$, and the facet function is increasing in each magnitude and 1-Lipschitz for the sum norm, $M$ bounds $1000\cdot4\cdot64\,\Phi$ from above. The second screen accepts only if
$$
2646\cdot256 M < 255000000 (S-4E).
$$
Multiplying through the scale factors shows that this implies $\Phi/D<255/256$. Otherwise the program rebuilds all four components directly from the generator terms in $\mathbb Z[\sqrt7]$, checks the error intervals and compares exactly. For a mixed-sign $u+v\sqrt7$ it compares $u^2$ with $7v^2$.

For each graph the code checks $6B+32\cdot2^N<2^{31}-1$ with $B$ the sum of absolute rounded coefficients. All Walsh partial sums are bounded by $B$. The spread expression has absolute bound $6B$ before taking its maximum. The second screen uses signed 64-bit arithmetic, with the larger scaled product below $3.0\cdot10^{18}$ using $B<2^{31}/6$ and $E\le2048$. For exact components at these sizes each integer coefficient is bounded by $2^{10}7^5$. Products for comparing two facet ratios have coefficients below $2^{57}$, leaving room for signed 128-bit square comparisons. The integer screens assume arithmetic right shifts of signed values and Clang vector comparisons.

## Independent fixed-output layout and cross-checks

[scan.cpp](scan.cpp) computes four separate Walsh transforms for each fixed output. Move the output to site zero and its first neighbor to the last site. Fix both sign bits at that neighbor to zero by the two independent involutions. Once the $n-1$ other inputs' $s$ bits and the output letter are specified, the neighbor bit is determined by the required $z_r$. Each component has exactly $L=2^{n-1}$ terms. The code verifies unique array placement.

The coefficient scale here is 2048 through ten inputs and 512 at eleven. Each component error is at most $L/2$. For the approximate absolute coordinates, the sum minus the floor of one third of the smallest is an upper bound for the approximate facet, because $a-2<2/3$. Allow $2L$ for all four component errors. The integer lower screen threshold is $D'-\lceil D'/256\rceil-2L$ for positive approximate denominator $D'$. Nonpositive $D'$ always goes to the exact path. The total absolute coefficient sum is checked for every root before transforming.

[replay.py](replay.py) verifies table hashes and uniqueness, contiguous segment coverage, arithmetic counts, ties, violations and recorded maximizing rows. For every graph reported at or above $255/256$ it recomputes the displayed argument by explicit multiplication in the four-letter Pauli alphabet, including local complex phases. It checks exact agreement between both layouts on their common rows. To check the global inequalities one must also run the C++ programs. The report parser alone cannot establish that an omitted graph was screened correctly.

## Exhaustion

- The nine-input control uses 3,132 connected classes, recovering the same ten reduced equalities as the earlier proof.
- Ten inputs use 40,457 connected classes and 116,661,157,888 reduced tests. The simultaneous algorithm counts twice this many at odd $N$. The fixed-output scan tests every reduced assignment once. The largest connected ratio is $(32+78368\sqrt7)/207488$.
- Eleven inputs use 1,274,068 connected classes and 16,031,485,526,016 reduced tests. The simultaneous algorithm covers every row. A second fixed-output calculation covers the first 10,000 rows. The largest connected ratio is $(756032+32\sqrt7)/(285856\sqrt7)$.

These are sign and output assignments after symmetry reduction. Equivalent physical protocols can occur among these assignments. The ratios above measure the facet function. See [reproduction instructions](../README.md#reproduction), [summary](verification.json) and the [segmented run](segments).

## Consequence for the five-qubit threshold

For any face-axis input of polarization $r$ with $0\le r\le r_*$, every Bloch component has magnitude at most $1/\sqrt7$, so the input belongs to $P$. Convexity gives $(|x|+|y|+|z|)/\sqrt3\le r_*$ on $P$. A strict improvement over the entire required interval would in particular improve the input at $r_*$. This proves the exclusion. The same induction works for independent subtrees with one quantum wire per edge after fixing each classical branch. The familiar five-qubit formula in [the original proof](https://github.com/DTitovAI/physics-commons-research/blob/edd0decbb312298946f709d4fee82981f8a140d4/problem-6/proof.md) supplies the sharpness statement above $r_*$.
