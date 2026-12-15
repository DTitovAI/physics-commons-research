# A sharp threshold for stabilizer trees with three-qubit links

Denis Titov · Independent researcher

## 1. Result

Let $a=\sqrt 7$, $t=1/a$ and $r_*=\sqrt{3/7}$. Use the face convention for the T state, with noisy inputs of Bloch vector $r(1,1,1)/\sqrt3$. Let $K_1$ be the convex hull of the six Pauli poles and eight corners $(\pm t,\pm t,\pm t)$.

**Theorem.** Take independent single-qubit inputs in $K_1$. An initial block may also process up to seven of them jointly and retain at most three qubits. At each vertex of any finite binary tree, apply an arbitrary stabilizer operation to both incoming registers, of at most three qubits **each**, retaining up to three qubits. Allow free stabilizer ancillas, Cliffords, Pauli measurements, discards and postselection. Every single-qubit output of positive probability belongs to $K_1$. Classical control and mixtures are allowed when each fine-grained history has this disjoint-branch structure. There is no other quantum link between branches.

In particular, every pure stabilizer Choi graph of rank-width at most three, **including the output among the vertices**, satisfies this obstruction. Independent blocks of up to seven inputs give additional cases outside this graph class. Section 7 separates both extensions by explicit graphs on fourteen inputs and one output.

**Output classification.** At the threshold, normalized three-qubit outputs with classical mixing have precisely nine Clifford orbits of extreme points. Six copies per attempted preparation suffice to generate the entire hull and five do not. Section 8 proves this stronger conclusion.

**Threshold.** Every unit face direction has projection at most $r_*$ on $K_1$, because the maxima on poles and corners are $1/\sqrt3$ and $\sqrt3/a$. Face twirling, Clifford alignment and iteration of disjoint rounds cannot beat this bound at the input radius $r_*$. A strictly improving round throughout an interval starting below $r_*$ would have to do so at $r_*$. The sharp infimum for the class is $r_*$. The [Bravyi–Kitaev five-qubit code](https://arxiv.org/abs/quant-ph/0403025) attains it from above. For completeness, take the positive checks XZZXI, IXZZX, XIXZZ, ZXIXZ and the all-equal logical Paulis. For coordinate $u=r/\sqrt3$, expansion gives success probability $(1+15u^4)/16$ and each logical numerator $6u^5-10u^3$ against that denominator. Rotate the negative face to the positive one by a Clifford. The coordinate gain is

$$
\frac{u(7u^2-1)(1-3u^2)}{1+15u^4}.
$$

It is positive between $1/\sqrt7$ and $1/\sqrt3$, so iteration tends to the pure endpoint. [five.py](five.py) checks the polynomials. The theorem gives a necessary condition on an improving code. Finding such a code, or excluding all codes on at most 29 inputs, remains open here.

**Change from [#1043](https://github.com/OpenRSI-Foundation/physics-commons/issues/1043).** That argument permitted $3+3$ at the last, single-output join. It needed a smaller child at an internal join and allowed initial blocks of six. We prove closure under $3+3\to3$ at **every** depth and prove the seven-input block rule. The five-qubit value and the earlier unrestricted finite-size bound are unchanged.

## 2. Interface with the smaller reductions

Use Hermitian Paulis $P_i=\mathrm{i}^{|x\land z|}X^x Z^z$ with $i=x+8z$ for a three-qubit label and exponent $f(i,j)$ defined by $P_iP_j=\mathrm{i}^{f(i,j)}P_{i\oplus j}$. The symplectic form is $f\bmod2$. Store expectations as $v_i/v_0$ with $v_0>0$.

For $j=2,3$, let $B_j$ be the convex hull of all Clifford images of products of $j$ listed generators of $K_1$. Set $K_2=B_2$. Set $K_3$ to the convex hull of $B_3$ and the Clifford orbits of the following five states. Start with state 0, the triple positive corner, $v_i=a^{3-|x\lor z|}$. Denote appending a positive corner and measuring $P_p\otimes Z$ at sign $s$ by $v[p,s]$. Use the logical Pauli $P_j\otimes X^{f(p,j)\bmod2}$. In order, states 1 through 5 are

$$
A=0[56,+],\quad B=0[56,-],\quad C=A[7,+],\quad D=A[25,+],\quad E=C[25,+].
$$

These transitions and the following smaller reductions use [the earlier derivation, Sections 2–5](https://github.com/DTitovAI/physics-commons-research/blob/7650ecddfeff003ca98c45e740af26f5fbef0b10/problem-6-tree-joins/proof.md). The needed data and checks are included here. No final-join enumeration from that proof is assumed.

* A nonzero refined stabilizer map has a pure stabilizer Choi vector. For $m$ inputs and $k$ outputs its Schmidt rank is $2^d$ with $d\le\min(m,k)$. Tracing out the outputs in its stabilizer expansion gives a multiple of the input code projector, up to transpose. Thus there are $m-d$ independent signed input checks. Diagonalize the local checks on each side by Cliffords. The remaining stabilizer projects bijectively to either $2d$-dimensional Pauli space and preserves symplectic products, so local Clifford changes reduce it to Bell pairs. Thus one can take any subset of the input checks first, decode, then do the other checks, padding with poles and applying an output Clifford if needed. Discards refine into Pauli outcomes. A pole on the input side can be absorbed as a free ancilla. Singular branches of probability zero contribute nothing. Conditioning a convex decomposition simply reweights by branch probabilities.
* A two-to-one check on corners is either local or equivalent to $ZZ$ by cyclic axis rotations. The two nonlocal absolute coordinate triples are $(\sqrt7/4,1/4,0)$ and $(1/3,0,0)$ up to permutation. Both belong to the stabilizer octahedron. A check on $K_3$ decodes to $K_2$. Appending one or two independent corners to $K_3$ and reducing to three qubits returns to $K_3$. Poles and any input or output Clifford are covered by absorption and padding. In particular a $K_2$ register can be used on the smaller side since its generators are Clifford products.
* For the one-corner rule, an old-only check reduces first. Otherwise normalize the fresh axis to $Z$. For the two-corner rule choose two checks. A combination omitting a fresh site allows one-corner steps, and a combination on the fresh pair alone reduces that pair first. Otherwise both fresh restrictions have rank two. The two old labels are an independent commuting pair. Choose their ordered plane basis $0<p<q<p\oplus q$. Cycle the fresh axes and permute sites to get $XX$ followed by $ZZ,ZY$ or $YY$. For an old observable $P_j$, multiply it by the first site's second axis to the power $f(j,p)\bmod2$ and the second site's $X$ to the power $f(j,q)\bmod2$. These lifts commute with both checks and preserve the logical multiplication table. [step.py](step.py) expands the signed projector in that basis.
* [proofcheck3.py](proofcheck3.py) and [check.py](check.py) verify the exact smaller-step tables, including the 26,460 signed two-corner branches of the seven-state implementation. For state 0 the single-corner step reduces to old support of size zero through three by site permutations and cyclic rotations. For nonzero support use labels 8, 24 and 56. The last gives $A,B$. The earlier implementation also used a sixth exceptional state $G$ coming from $A$ with $p=1,q=48$, fresh checks $XX,ZZ$, both signs positive. [verify6.py](verify6.py) now eliminates it by [47 terms](eliminate.json). Signed Clifford maps are verified on every label against multiplication by each basis generator. The 63 nonidentity entries match after exact cross multiplication and the identity entry has positive slack, filled by the maximally mixed state. Hence the six- and five-exceptional-state hulls coincide.

The vectors of $B_3$ are generated by [basis.cpp](basis.cpp). Choose an unordered triple of mutually orthogonal, nondegenerate symplectic planes. They give three encoded qubits. Internal axis orders and signs are immaterial since all poles and all signs of the corners are used. Include multiplication signs across the three factors. The 1,120 plane decompositions yield 665,240 distinct columns. The 126 signed single-axis states are also in $B_3$ by a Clifford on one pole and two maximally mixed qubits.

## 3. Three checks on two full registers

It suffices to project two $K_3$ generators by three independent commuting checks and decode to three qubits. Further reductions are in Section 2. A product with a pole on either side reduces to a smaller join. Up to independent input Cliffords the remaining generators are states 0 to 5. All are positive definite as normalized compressions of positive-definite corner products. The representatives are ordered with the higher state index first.

For two copies of 0, take the three check combinations as $\mathbb F_2^3$. If some site restriction has rank below two, two checks omit that site. Reduce five inputs to three and then append the sixth. Otherwise every restriction has a one-dimensional kernel. Its nonzero vector is the binary cross product of the two rows of the local restriction. Pairwise commutation is exactly the vanishing of the sum of these cross products. Six distinct nonzero vectors of $\mathbb F_2^3$ cannot sum to zero since the seven together do. Hence two kernels coincide. A check then acts on at most four inputs. Do it on four and absorb the other two.

If any combination is local to one register, reduce that register to $K_2$ first. If just the second register is 0, use its three independent fresh sites. A rank-deficient fresh restriction gives two checks omitting that site, hence a $3+2$ step and one arrival. Two equal fresh kernels give a check on the first register and at most one fresh site, then a $3+2$ step. Only rank-two fresh restrictions with distinct kernels require the enumeration. The computation also checks these fresh cases for $G$ as a redundant control.

In every remaining case both projections of the check space are injective. The induced alternating forms are equal by commutation. In dimension three their rank is zero or two. Choose ordered triples $p=(p_0,p_1,p_2)$ and $q$ for these projections. In each the sole possibly nonzero upper-triangle pairing is that of entries 0 and 1, equal to $\tau\in\{0,1\}$. The check operators are $S_i=P_{p_i}\otimes P_{q_i}$. All eight signs are included. Thus the 22,680 or 30,240 local frames in [frames.h](frames.h) cover both possibilities.

For each side choose auxiliary labels $d_i$ as follows, writing $e_i$ for the choices on the right.

* If $\tau=0$, take mutually commuting duals $[p_i,d_j]=\delta_{ij}$.
* If $\tau=1$, take a symplectic pair $d_0,d_1$ in the perpendicular of the triple and a commuting partner $d_2$ orthogonal to that pair, with $[p_i,d_2]=\delta_{i2}$. Such a pair exists because the perpendicular modulo its radical has dimension two.

With a pair of labels indicating tensor factors, the logical $X$ and $Z$ triples are

$$
\begin{aligned}
\tau=0:\quad X_i&=(d_i,e_i),& Z_i&=(p_i,0),\\
\tau=1:\quad X&=((d_0,0),(0,e_0),(d_2,e_2)),&
 Z&=((d_1,0),(0,e_1),(p_2,0)).
\end{aligned}
$$

They commute with the checks and have canonical pairings, so they give a full logical algebra. [merge.h](merge.h) verifies those pairings, then lifts each Hermitian logical $P_j$ to $L_j$ by matching its multiplication phases. For syndrome $s$ the vector entry is the product-input expectation, with a common positive scale, of

$$
\sum_{b\in\mathbb F_2^3}(-1)^{s\cdot b}S_0^{b_0}S_1^{b_1}S_2^{b_2}L_j.
$$

Expanding the eight terms and applying the binary character transform computes all syndromes in integers. The identity coefficient is checked positive. Any other decoding frame is related by a logical Clifford.

## 4. Symmetry reduction and count

A change of generating triple acts **simultaneously** on both sides. Its group $H_\tau$ has order 168 for the alternating form zero and 24 for rank two. In the latter case fix the radical vector and choose a basis modulo the radical with two free radical components. Changing generators can induce a sign shift. It permutes the set of all eight syndromes.

For each side [group.h](group.h) enumerates 1,451,520 symplectic frames by assigning images of a Pauli basis with prescribed pairings. Construct the lift with positive basis images by multiplication. Remaining lifts differ by an arbitrary sign character. Retain a permutation only if a lift preserves all state coefficients. For states 0 through 6 this gives group orders 162, 24, 24, 24, 6, 2, 4. In particular the first group consists of the site permutations and independent axis cycles, which already give 162, so it preserves the fresh-site test.

For two exceptional inputs we also use simultaneous conjugation. [symmetry.h](symmetry.h) checks a symplectic map $F$ and a character for each input. If $\epsilon_j$ is the signed lift including that character, it verifies
$$
v_j=(-1)^{|x_j\land z_j|}\epsilon_j v_{Fj}.
$$
Thus complex conjugation followed by this Clifford fixes the input. The two maps can be used together since conjugating the whole operation and both inputs conjugates the logical output up to a Clifford. The target hull is conjugation invariant by the same identities and by conjugation of the product generators. No independent partial transpose is used. The square of the induced action is a local stabilizing symmetry, so the action on local orbits is involutory. For equal input indices we can also swap the registers.

[main.cpp](main.cpp) first minimizes each local ordered triple under its input symmetries. Minimize the left triple further under $H_\tau$, then keep only right triples minimal under changes preserving this left minimum. For the swap, simultaneous conjugation and their product when applicable, test if the transformed pair has a smaller canonical representative. A discarded pair is thus equivalent to one strictly smaller in lexicographic order. This descent alone suffices for coverage.

As a second count, [orbits.cpp](orbits.cpp) uses fixed points instead of lexicographic filtering. On the ordered local orbits write $f_i(h)$ for the number fixed by $h$. For a fresh right side average $f_i(h)f_0(h)$ over $H_\tau$. For two distinct exceptional inputs do the analogous average over $H_\tau$ with and without simultaneous conjugation. For equal inputs average $(f_i(h)^2+f_i(h^2))/2$ over this extended group, since the second term counts the swapped fixed pairs. This is the orbit-counting lemma on a finite set. Multiply the results by eight. The two ways agree in all [42 rows](orbits.txt), totaling 4,534,808 signed tests for $\tau=0$ and 50,996,720 for $\tau=1$. The 418,784 fresh-side tests are included in these counts. Counts refer to the chosen representatives with all signs, without deduplicating equal outputs.

## 5. Exact membership checks

All remaining six-to-three outputs are covered using $B_3$ itself. The test for a normalized Pauli vector $x$ uses normalized columns $b_\ell$ and nonnegative weights $\lambda_\ell$. It suffices that
$$
\sum_\ell\lambda_\ell+\sum_{j=1}^{63}\left|x_j-\sum_\ell\lambda_\ell b_{\ell j}\right|\le1 .
$$
Use one signed axis state per residual and put any slack on the mixed state. This is a convex decomposition, including the equality case. The comparison is made after multiplying through by the strictly positive identity coefficient and clearing all weight and column denominators.

* [fast.h](fast.h) proposes integer weights on pure stabilizers. There are 135 maximal isotropic subspaces of dimension three. For its eight signed pure states, take the positive parts of their Pauli dot products with an integer vector $y$. Divide all weights by $1080\cdot8192$. A signed character transform computes the eight dot products, and a second one accumulates the weighted columns. The floating iteration chooses $y$ only. [audit.cpp](audit.cpp) compares all 1,080 columns with the direct basis generator and checks the transform on 128 inputs.
* [cover.h](cover.h) and [extra.h](extra.h) search for explicit coefficients by pivots with a growing choice of columns, including mixed-axis states and Clifford products. Round candidate weights to nonnegative multiples of $2^{-27}$ and re-evaluate the displayed inequality exactly. In [basis.cpp](basis.cpp) absolute codes 1 through 4 denote $1,t,t^2,t^3$. With denominator 49 these have numerators $49,7a,7,a$.
* For the exceptional numerical searches without a successful rounded cover, [pending.cpp](pending.cpp) reconstructs the relevant output using the case labels. [certificates.py](certificates.py) checks [quadratic-integer certificates](fixes.json) using arbitrary-precision Python integers. In each record with positive scalar $D$, nonnegative $\mu_i$ and unnormalized columns $V_i$, it verifies equality of all 63 nonidentity coefficients of $Dv$ and $\sum_i\mu_iV_i$ and a nonnegative difference at index zero. Failure to produce an exact cover stops the verification. A floating estimate on either side of one is never a verdict.

**Arithmetic audit.** For $p+qa$ use signs and compare $p^2$ with $7q^2$ when signs differ. Input coefficient bounds are $(364,64)$ and eight-term output bounds are $(X,Y)=(1289344,372736)$. Single products and the eight-term transforms fit signed 32 bits. The 1,080 stabilizer weights before division are at most $8\cdot200000$, so even the identity sum is bounded by $1,728,000,000$. For the pivot covers, reject total numerator above $N=2^{27}$. Each coordinate of the cleared residual has component bounds $N(98X+49Y)$ and $N(98Y+7X)$, since the two column component sums are bounded by $49N$ and $7N$. The same bounds dominate the stabilizer-only test. Adding 63 residuals and the initial budget gives components below $1.25\cdot10^{18}$, within signed 64 bits. Squares with the factor seven fit signed 128 bits. The seven-input test below has smaller component bounds. The integer routines do not divide by a numerical approximation.

[Verification output](checks.txt) gives the certificate counts. [matrix.py](matrix.py) also constructs the two three-qubit density matrices and the projectors and logical observables as complex matrices for one check triple per row with all signs, plus the pending vectors. This is a diagnostic, separate from the exact coverage.

## 6. Seven independent inputs

A pole can be absorbed, so take seven positive corners and four independent commuting checks. Write $V=\mathbb F_2^4$ for the combinations of the checks. The restriction at site $i$ is a pair of covectors $x_i,z_i$ on $V$. There are three elementary reductions.

1. A restriction of rank at most one leaves three checks omitting that site. Process the other six down to three and append the last site.
2. Equal rank-two kernels at two sites give two independent checks omitting the pair. Reduce five sites to three and append the pair.
3. A nonzero combination in three kernels is supported on at most four sites. Project those four to three, then use the three-against-three result with the other three independent corners.

Otherwise the kernels are seven distinct binary planes, no nonzero vector in more than two. For each of the 35 possible planes its annihilator has a basis $x_i,z_i$. The wedge $x_i\wedge z_i$ is independent of this basis since the only nonzero determinant is one. Global commutation is precisely
$$
\sum_{i=1}^7 x_i\wedge z_i=0.
$$
[patterns.py](patterns.py) enumerates all seven-subsets of the 35 planes using these six binary conditions and the incidence bound. There are 2,880 sets. Applying all 20,160 invertible binary changes of basis to the first set gives exactly the entire set of survivors. Site order is immaterial.

At each site the six ordered bases of its annihilator fall into two classes under the cyclic permutation of the three Pauli axes fixing the positive corner. The swap represents the other class. Thus one must test $2^7$ orientations and $2^4$ sign choices. [seven.py](seven.py) builds a logical symplectic basis in the centralizer modulo the checks, verifies all multiplication phases against the six generators and computes the vectors. A Pauli string of weight $w$ contributes $a^{7-w}$ times its projector sign. [seven.cpp](seven.cpp) verifies all 2,048 covers by the exact residual inequality of Section 5. This proves the additional initial-block rule. As a separate diagnostic, [matrix7.py](matrix7.py) checks the trace and purity on 64 cases using seven physical qubits.

## 7. Graph formulation and separation

Use a pure stabilizer Choi graph on the inputs and the single output. Local Clifford choices can be absorbed at the leaves and output. For a cut with binary cross-adjacency rank $d$, the cross-phase matrix has $2^d$ distinct orthogonal row characters, so its Schmidt rank is $2^d$. Its support on the input cluster is a stabilizer code. For a binary split, the parent support is contained in the product of the two child supports, by partial tracing. Clifford encoding isometries exist for all these codes by diagonalizing their checks. Composing a parent encoder with the two child decoder adjoints is a stabilizer map on the logical registers. Taking the tensor contractions in the input-to-output direction gives the transposed maps, also stabilizer maps. Equivalently the maps have stabilizer Choi tensors and are contracted by Bell projections. Normalization scalars do not affect the conditional outputs.

For an unrooted subcubic decomposition tree of cut ranks at most three, root next to the output. Each child edge then needs at most three logical qubits. Section 3 removes the smaller-child restriction everywhere. This proves the rank-width claim. Additionally a subtree of at most seven inputs can be replaced by a single leaf whenever its external cut rank is at most three, independently of its internal cut ranks. The rest of the tree must still obey the link bound. Splitting such a leaf into groups of at most three and four shows that the resulting graph always admits width at most four.

**Example 1.** [graph.py](graph.py) gives a 15-vertex adjacency matrix by row masks. A central node joins three consecutive groups of five, each with cut rank three and a split into two and three. All remaining cuts have rank at most three. For a stronger version of the previous test, allow any cluster of at most seven leaves with admissible external rank, and even permit a full-width join if one child has at most three original leaves. Otherwise require one child rank at most two except at the final join. For every subset of admissible rank, mark it possible if it is a permitted base or has a permitted split into two previously marked sets. Exhaustion reports zero possible choices of the output for this relaxed old criterion. The new rank-width criterion works for every choice.

**Example 2.** [beyond.py](beyond.py) gives another graph of the same size. Use the last vertex as output. The two consecutive seven-input blocks both have cut rank three. Their decoded outputs can be joined at the root. Yet binary subset recursion with cap three and ordinary leaves reaches no input subset of size eight or more, while cap four succeeds. Rooting at the chosen output loses no unrooted decomposition. Base subsets of size at most the cap can always be split arbitrarily. Thus this graph has rank-width exactly four.

Both graphs have a nonisolated output, hence define full-output-rank Choi maps. These are strict separations between **structural sufficient tests**. They do not prove a lower bound for every alternative implementation of an individual map, nor do they cover all graphs of rank-width four.

## 8. Smallest exact resource bound for the output state

Fix the positive corner at $r_*$. Let $R_j$ be the convex hull of normalized three-qubit outputs obtainable by an arbitrary postselected stabilizer operation on at most $j$ copies, including free stabilizer ancillas. Taking the hull permits arbitrary external classical mixtures. Let $R_{\rm tree}$ refer to any finite tree from Section 1 with a three-qubit output, also allowing these mixtures.

**Classification.** The entire reachable set is
$$
R_{\rm tree}=R_7=R_6=K_3,\qquad R_5\subsetneq R_6 .
$$
It has exactly **74,208,920 vertices in nine Clifford orbits**. The least number of copies that suffices for each orbit is given below.

| Minimum copies | Representative | Orbit size |
|---|---|---:|
| 0 | three poles | 1,080 |
| 1 | one corner and two poles | 10,080 |
| 2 | two corners and one pole | 80,640 |
| 3 | three corners | 573,440 |
| 4 | $A$ | 3,870,720 |
| 4 | $B$ | 3,870,720 |
| 5 | $C$ | 3,870,720 |
| 5 | $D$ | 15,482,880 |
| 6 | $E$ | 46,448,640 |

**Upper inclusions and attainability.** Sections 2–6 give $R_{\rm tree}\subseteq K_3$. The other inclusions follow since all listed products use at most three copies, the corner signs are related by single-qubit Cliffords, and the definitions of $A$ through $E$ prepare them from four, four, five, five and six copies. All defining projections have positive probability. A sequential construction on at most six inputs is itself a stabilizer operation on those inputs. Therefore even arbitrarily large trees give no additional normalized three-qubit states. This also holds if a tree starts with independent inputs from $K_1$.

In real affine dimension 63 every hull point uses at most 64 columns. If there are more, shift the weights along an affine dependence until one weight vanishes, then repeat. To realize a desired finite mixture with weights $w_i$ and positive success probabilities $p_i$, choose the branch probabilities proportional to $w_i/p_i$ and condition on success. The six-copy bound concerns the resource per attempted preparation and the normalized successful state, with arbitrary classical mixing. It gives no preservation of success probability, expected cost, external correlations or the original channel on other inputs.

**Lower layers.** With at most three copies, a branch either has full input Schmidt rank and is a Clifford embedding with padding, or it compresses to fewer logical qubits. The smaller reductions in Section 2 put the latter in the hull of products with at most that many corners. Thus only the corresponding initial product layers are needed. For four copies the first check reduces by the one-corner table to $B_3,A,B$ up to Clifford and convex hull.

For five copies take two independent commuting input checks. If the restriction is injective at every site, the two operators anticommute locally at all five sites, contradicting global commutation. Thus some combination omits a site. Perform it on the other four, then append that site. From the product layer this adds at most $A,B$. [costs.py](costs.py) checks in the verified transition table that the only additional orbits required from $A,B$ are $C,D$. A compression below three logical qubits is already covered by the smaller layers. Consequently $R_5$ is the hull of $B_3$ and just the first four exceptional orbits.

**Product vertices.** Each one-site generator is extreme in $K_1$, exposed by its Pauli axis or face direction. If a marginal of a state in $K_3$ equals such a generator, condition on separate Pauli measurements on the other two qubits. All conditional marginals belong to $K_1$ and average to the given extreme point. Every outcome of positive probability therefore gives that same marginal. Since the measured projectors span the two-qubit Hermitian operators, the state factors across this cut. In any decomposition of a product generator the three one-site marginals of every term must coincide with the originals. Applying factorization forces every term to equal that product. Clifford invariance proves extremality throughout $B_3$'s generating list. The four product orbits are disjoint by purity, and their sizes follow from the column enumeration.

**Other vertices.** For each $i=1,\ldots,5$ take row $w_i$ of [witness.txt](witness.txt) in label order starting with identity coefficient zero. Define
$$
F_i(\rho)=\sum_{j=1}^{63}w_{ij}\operatorname{Tr}(\rho P_j).
$$
[vertices.cpp](vertices.cpp) verifies that $F_i$ is strictly above 1,000,100 at representative $i$ and strictly below 1,000,100 on every product column and every member of the other four exceptional orbits. To see the exhaustive test, for each of the 1,451,520 symplectic maps $f$ take the lift signs $\epsilon_j$. Check the signed multiplication rule for each basis generator and every $j$. Apply a length-64 character transform to
$$
w_{ij}\epsilon_j v^{(m)}_{f(j)},\qquad m\ne i .
$$
The 64 components give all lifts without normalizing. Subtract $1000100 v^{(m)}_0$ and check strict negativity in the quadratic ring. This gives 1,857,945,600 signed comparisons. Absolute weight entries are at most $10^6$, so component magnitudes are below $2.4\cdot10^{10}$, within signed 64 bits with signed 128-bit squared comparisons.

A maximizing vertex for each functional must consequently lie in the designated orbit. Clifford transitivity sends this vertex to every other member of its orbit. In particular no orbit can be omitted. Counting the signed stabilizers gives orders $24,24,24,6,2$ in the projective Clifford group of order $64\cdot1451520$. Division gives the table. The strict separations and the lower-layer argument prove the copy minima, including the necessity of six for $E$.

**Robustness.** For the fifth row, direct substitution gives
$$
 F_5(E)-1000100=\frac{-251246592+95015496\sqrt7}{364+4\sqrt7}>375 .
$$
For every $\sigma\in R_5$ put $\Delta=E-\sigma$ and $D=\tfrac12\|\Delta\|_1$. Positive and negative eigenvalues have total absolute mass $D$ each, so $\|\Delta\|_2\le\sqrt2 D$ in Hilbert–Schmidt norm. Pauli orthogonality and Cauchy–Schwarz imply
$$
375<F_5(E)-F_5(\sigma)\le4\sqrt{\sum_j w_{5j}^2}\,D .
$$
The square sum is 8,130,644,796,025. Hence **$D>1/30500$** by an integer comparison in [costs.py](costs.py). This is a lower bound on approximation error for a particular three-qubit output, separate from the sharp one-qubit threshold.

