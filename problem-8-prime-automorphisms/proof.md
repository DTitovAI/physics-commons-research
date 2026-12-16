# Large prime symmetries in three ranges of distance-five binary stabilizers

Denis Titov · Independent researcher · OpenPhysics-Bench, Problem 8

**Theorem.** Consider a binary stabilizer code of distance at least five, with phases suppressed. Assume its automorphism group inside local Clifford actions and coordinate permutations contains an element of prime order $p>7$. Equivalence is by these same kinds of operations.

* At $n=22,\ k\ge10$ there is no such code.
* At $n=23,\ k\ge10$ there are exactly three classes. All have $k=10,d=5$ and admit a permutation with two 11-cycles and one fixed point. The stabilizers have respectively 36, 58, 68 elements of weight twelve.
* At $n=26,\ k\ge13$ there is no such code.

Degeneracy is permitted in the hypothesis. The proof has a finite enumeration part with two implementations. The symmetry assumption matters. In particular there is no general nonexistence conclusion at lengths 22 or 26.

## 1. The check space and fixed positions

Let $S\subset(\mathbb F_2^2)^n$ be the isotropic space of stabilizer rows of dimension $r=n-k$. The pairing on a site is $(x,z)\cdot(x',z')=xz'+zx'$. Every element of $S^\perp$ supported on at most four sites belongs to $S$. Write a generator matrix in pairs of columns $(a_i,b_i)$ with labels in the dual of the row space. At site $i$ the three errors have syndromes $a_i,b_i,a_i+b_i$ in some order. Commutation of the checks means $\sum_i a_i\wedge b_i=0$, using the alternating matrix $ab^t+ba^t$.

Each local group is $\mathrm{GL}_2(\mathbb F_2)$ of order six. Our prime-order action projects to a permutation of order $p$. On each length-$p$ cycle, the product of local twists around the cycle must be the identity. Choosing local bases successively eliminates all twists. At fixed positions the local action is trivial. We may thus assume a pure permutation.

The average $1+\sigma+\cdots+\sigma^{p-1}$ is a projection onto the fixed subspace $T$ of $S$. Its kernel $W$ is a direct sum of nontrivial irreducibles, each of dimension $m=\operatorname{ord}_p(2)$, by the Frobenius orbits of the nonidentity $p$th roots. Each moving cycle must have nonzero projection of $W$ onto it. Otherwise all checks are constant there. Two equal $X$ errors on one pair of those sites and two equal $Z$ errors on another pair intersecting the first in one site would both commute with $S$. Their weights force both into $S$ although they anticommute.

For $p=11,13,17,19,23$ respectively, $m=10,12,8,18,11$. These exhaust the prime possibilities, and $r\le13$ throughout. Thus $W$ is a single irreducible whenever possible. Set $t=\dim T=r-m$.

**Fixed-site bound.** If $f$ positions are fixed, then $\min(f,8)\le t$. Indeed take disjoint sets $A,B$ of fixed positions of sizes at most four, allowing the empty set. Let $s_C$ denote the dimension of stabilizers supported entirely on $C$. On $C$ the checks from $W$ vanish. The supported centralizer is the supported stabilizer, so $s_C=2|C|-\dim(T|_C)$ for $C=A,B$. Stabilizers supported on $B$ belong to $T$ and vanish on $A$, giving $\dim(T|_A)\le t-s_B$. The reverse bound holds with the sets exchanged. Addition gives $t\ge |A|+|B|$.

For 17 the fixed count is at least five and exceeds the respective bounds $4,5,5$ on $t$ at lengths $22,23,26$ (the counts are $5,6,9$). For 19 the dimension already fails. A single 11-cycle or 13-cycle leaves too many fixed sites. Two 11-cycles at length 26 leave four, while $t\le3$. A 23-cycle at length 26 leaves three, while $t\le2$. We are left with two 11-cycles at length 22 or 23, two 13-cycles at length 26, and one 23-cycle at length 23.

## 2. The single 23-cycle

Constant checks have dimension at most one by isotropy on an odd number of sites. Each binary component sequence of a stabilizer row is a sum of a constant and a projection of $W$. Under the cyclic shift its Fourier support outside zero is confined to at most one of the two nonzero Frobenius orbits. Thus some primitive root $\alpha$ gives simultaneous polynomial zeros at $\alpha,\alpha^2,\alpha^3,\alpha^4$, since $1,2,3,4$ lie in one doubling orbit modulo 23. A sequence supported at at most four distinct positions $j$ and vanishing there is zero by the Vandermonde matrix on the distinct nonzero numbers $\alpha^j$. Consequently $S$ has no nonzero row of weight at most four.

Identify the moving syndromes with $\mathbb F_{2048}$ and shift with multiplication by an element of order 23. One can choose any such element by renumbering sites by a unit modulo 23. The two moving labels at one site must be independent over $\mathbb F_2$. Otherwise one symbol has constant syndrome, and placing that symbol twice gives a weight-two centralizer element. Choose local axes so the fixed labels are $(0,0)$ or $(1,0)$, and then rescale the moving labels to $(1,y)$.

The `prime23` function of [make.py](make.py) uses the modulus $x^{11}+x^2+1$ and verifies order 23 for $x^{89}$ in this quotient. This also certifies a field. If no irreducible factor sees order 23, $x^{89}-1$ is nilpotent and the order must be a power of two. A factor seeing order 23 has degree divisible by 11, hence fills the whole modulus. For each fixed pattern all 2046 choices $y\ne0,1$ fail injectivity of syndromes of errors of weights zero through two. Such injectivity is equivalent to absence of nonzero centralizer elements of weight at most four, by splitting their supports into two parts. Thus the single cycle is excluded.

## 3. Purity for two cycles

For $p=11,13$ the cyclotomic polynomial $\Phi_p$ is irreducible over $\mathbb F_2$. The moving syndrome labels on the two cycles are in the same field $K=\mathbb F_2[x]/(\Phi_p)$ and shift by multiplication by $x$. The other labels, in $\mathbb F_2^t$, are constant on each cycle.

At length 23, if the singleton pair of labels has rank below two, a weight-one Pauli on that site commutes and so is in $S$. All other checks can be cleared at that site by adding this row, since they commute with it. Deleting the site and that row gives the excluded length-22 case once proved, preserving $k$ and the distance lower bound. We treat length 22 with no singleton first, and henceforth assume a singleton, when present, has rank two.

In each cycle the two moving labels at a site must be independent. A dependence gives one symbol with constant syndrome along that cycle. Placing that symbol at two sites gives a stabilizer row by the distance assumption. All choices of pairs span the even-weight symbol subspace on that cycle, of dimension $p-1$. These rows have zero orbit average and thus fill $W$, contradicting its nonzero projection to the other cycle.

If a row has nonzero $W$ component, its symbols on each cycle have full affine span in $\mathbb F_2^2$. Indeed a linear functional constant on that cycle would vanish on the moving part there by taking the orbit average. Applying shifts, it would vanish on that cycle for every element of $W$ by irreducibility. A nonzero such functional contradicts the independence just proved. Hence there are at least two nonzero symbols on each cycle. A row of $T$ alone has a full nonzero cycle or is supported on the singleton, where rank two rules out the latter for a nonzero row.

Suppose a row of weight four remains. It has two distinct nonzero symbols on each cycle, with zero on the singleton. Shifting by the directed separation of the first pair gives exactly one overlapping site with noncommuting symbols on the first cycle. For cancellation the second pair must have the same separation up to sign. Order both pairs with the same separation. Rotate one cycle and apply a constant local basis change there so the two blocks agree. Subtract the orbit average. This gives a nonzero moving row with equal blocks, whose translates span $W$. All moving rows now have equal blocks. Put an $X$ error at two different positions and repeat it at the matched positions in the other block. This weight-four word commutes with $W$ by cancellation and with $T$ by even parity in each cycle. It cannot be in $S$, since it is nonconstant with affine span only one. This contradiction proves purity through weight four. It justifies the full injectivity test without excluding degenerate codes by assumption.

## 4. Exhaustive fixed labels

Represent a vector of $t$ fixed bits as a nonnegative integer with bit zero first. In the six-digit strings below the three successive pairs give the fixed labels on the first block, second block and singleton. An absent singleton contributes zeros. The labels span $\mathbb F_2^t$. The three wedges sum to zero because each block has odd length. Mixed moving and fixed terms vanish by the orbit sum.

With no singleton the complete list up to changes of basis, cycle exchange and constant local operations is

* $t=0$ — `000000`.
* $t=1$ — `100000`, `101000`.
* $t=2$ — `102000`, `121200`.

Indeed zero wedges correspond to ranks at most one. If both wedges are nonzero and equal, both pairs span the same plane. At length 26 only $t\le1$ is available.

For the singleton case $2\le t\le3$. If one of the two cycle wedges vanishes, the other plane equals the singleton plane. The remaining pair either vanishes, spans a line in that plane, or spans a line outside it. These yield `120012`, `121012` and `124012`. If all three wedges are nonzero, they are distinct. In dimension two this is impossible. In dimension three two planes meet in a line, with generator $e$. Write their wedges as $e\wedge u,e\wedge v$. The third is $e\wedge(u+v)$. The basis $e,u,v$ yields `121416`. Local changes of basis within pairs preserve the wedge, since every invertible binary two-by-two matrix has determinant one.

## 5. Finite enumeration and equivalence

Use [cycles.cpp](cycles.cpp). The four moving labels at the two origins can be written $(1,y,z,w)$ by common scaling. Each pair has two distinct nonzero entries. Rotate the second cycle so $z$ is the smallest integer of its orbit, in binary polynomial coordinates with constant bit first. No other reduction is needed before testing. The moving columns on any cycle span $K$ because an orbit of a nonzero vector spans it. The moving and fixed spans split by orbit averaging.

The moving wedge sum is invariant under simultaneous shift. The function `charge` computes contraction of one cycle's wedge sum with the constant-coefficient functional. Vanishing of the total contraction suffices. Its translates span the dual by irreducibility, and all those contractions vanish by invariance. This explains the equal-charge buckets.

The syndrome of an error involving a moving site and of weight at most two must have nonzero moving part, since such an error has $p$ distinct translates. Mark the least representative of its syndrome orbit, retaining fixed bits. For one-site errors take the two origins and three symbols per origin. Combine also with each singleton symbol when present. Within a cycle the two-site representatives have offsets 1 through $(p-1)/2$ and all ordered symbol choices. Between cycles take all $p$ offsets. These exhaust the nonfixed orbits exactly once. The identity and singleton-only errors are already distinct fixed syndromes. Reject a repeated representative or a fixed syndrome for a nonfixed error.

For each fixed pattern at 11 the program tests 3,035,892 normalized commuting choices, and at 13 it tests 82,495,980. All fail except two patterns at length 23. The following are the complete surviving groups from [counts.txt](counts.txt).

| Fixed labels | Passing tuples | Representatives |
|---|---:|---|
| `124012` | 240 | $(1,54,29,581)$ and $(1,150,43,360)$ |
| `121416` | 80 | $(1,38,163,115)$ |

For the upper bound on the number of classes, `canon` takes the least tuple reached using common field squaring, exchanging cycles, invertible constant binary operations on each pair, common rescaling and rotation of the second cycle. Squaring reindexes the sites by doubling with a change of moving basis. Local operations and exchange are allowed here when the fixed row space can be restored, also allowing a singleton change. Equality of row spaces is exactly this condition. Thus each move realizes an equivalence. It suffices that every survivor reaches one of the three tuples, even if more equivalences could exist.

As a separate check, [crosscheck.cpp](crosscheck.cpp) uses even-parity words of length $p$ with cyclic rotation. This is the same simple module since each class modulo the all-ones word has a unique even representative. Any nonzero first label may be fixed by a module automorphism, here the word encoded as 3. The wedge sum in ambient coordinates is a circulant matrix, computed by circular cross-correlations. The second program explicitly lists all syndromes, without the syndrome orbit reduction. Its [counts](crosscheck.txt) agree on all patterns.

Finally [make.py](make.py) builds the three representatives. It checks rank 13, commutation, the order-11 permutation, all 2347 weight-zero through weight-two syndromes per code, and an explicit logical operator of weight five for each. It finds 1155, 1199, 1155 weight-five logical Pauli words modulo phase outside the stabilizer, counting each word via its ten splits into weights two and three. The weight-twelve counts in the stabilizer, obtained by listing all 8192 elements, are 36, 58, 68 in the displayed order. They are invariant under all allowed equivalences and pairwise different. See [checks.txt](checks.txt). This proves the matching lower bound of three and completes the classification.
