# Conditional structure at 512 product coordinates and a trace-distance obstruction below 512

## 1. Statements

Let $c_x$, $x\in\{0,1,2,3\}^8$, be the coefficients of a normalized pure state in any local orthonormal product basis. Suppose every reduction to four positions equals $I/256$. Write $C=\{x:c_x\ne0\}$, and use Hamming distance.

* Every squared product overlap is at most $7/2560$. More generally, the probability of any set of $k$ basis strings, for $256\le k\le512$, is at most $1-3(512-k)/2560$. In particular $|C|\ge512$. The bound concerns product-basis support, which is different from tensor rank.
* If $|C|=512$, then all nonzero coefficients have modulus $1/\sqrt{512}$, and distinct support words differ in at least four positions. Across each balanced cut the support splits into 128 complete two-by-two rectangles.
* In this equality case, each support word has 41 words at distance eight. Exactly 35 are its opposite rectangle corners, one for each cut. In the remaining six words, each of the three symbols distinct from the original symbol appears exactly twice at every position.
* Support 513 is impossible, whether or not support 512 exists.

These are necessary conditions over arbitrary complex coefficients. They neither construct an AME(8,4) state nor prove nonexistence.

## 2. Application of the classical moment bound and its stability under small tails

For any fixed string, its eight single-site match indicators are four-wise independent Bernoulli variables with success probability $1/4$. [Berend, Ernst, Kontorovich and Kumar, Theorem 2.5](https://arxiv.org/html/2407.18688v1) gives the exact classical value $M(8,4,1/4)=7/2560$. Substituting in their formula gives $(1/4)^2(1-6/4+15/16)/10$. This is the classical input to the support threshold. The following polynomial verifies this special case directly and is also used in the approximate estimate in Section 7.

Draw $X$ with probability $|c_x|^2$. All marginals on at most four positions are uniform. Fix a word $z$ and let $J$ be the number of positions in which $X$ agrees with $z$. Then $\mathbb E\binom Jt=\binom8t 4^{-t}$ for $0\le t\le4$. The polynomial $g(j)=j(j-1)(j-3)(j-4)$ is nonnegative at every integer. It gives

$$
\Pr(X=z)\le \mathbb E g(J)/g(8)
=\sum_{j=0}^8\binom8j 3^{8-j}g(j)/(4^8\cdot1120)=7/2560.
$$

The same argument works in every local basis, hence also for every unit product vector completed to such a basis. The polynomial method here is the classical bounded-independence moment argument. In fact the cap is exact for this classical relaxation. Take $J=0,1,3,4,8$ with probabilities $27/512,15/32,63/160,21/256,7/2560$. Choose the matched positions uniformly at that size, and all unmatched symbols independently and uniformly from the other three choices. The binomial moments above hold. Inclusion-exclusion gives independent match indicators on up to four positions, hence uniform symbol marginals there. This example asserts nothing about quantum phases.

Group all words by four fixed coordinates. Each of the 256 bins has mass $10/2560$, so each needs at least two words. A selection of $j$ entries in any bin captures at most $\min(7j,10)/2560$. The first selected entry can add at most 7 units to the envelope, the second 3, and later ones zero. Summing the envelope over the bins proves the asserted tail bound. Equivalently even a normalized 256-term vector in an arbitrary local basis has squared overlap at most $0.7$ with any such perfect tensor, by orthogonal projection and Cauchy–Schwarz.

## 3. Rectangles and integer certificates

At equality, all four-position bins have exactly two words. This is an index-two orthogonal array. The combinatorial sparsity theorem of [Beasley, Brualdi and Shader, Theorem 2.2 of *Combinatorial Orthogonality*](https://link.springer.com/chapter/10.1007/978-1-4613-8354-3_11) gives a useful structural proof. Independently permute rows and columns to split the unitary into connected support components. Each component has equally many rows and columns because both its rows and its columns are orthonormal. A component of order $m$ is fully indecomposable: a square block triangular unitary is block diagonal, so a further triangular decomposition would disconnect its support. Its zero pattern is combinatorially orthogonal because two distinct rows or columns cannot have exactly one common nonzero. The theorem gives at least $4(m-1)$ nonzeros for $m\ge2$. Every row and column has at least two nonzeros by Section 2, excluding components of order one. A component of order $m\ge3$ would therefore have at least $2m-4\ge2$ entries in excess of $2m$. At total support $512=2\cdot256$ there is no such excess. All components are full $2\times2$ blocks. The following direct row argument gives the phase relation needed below. Across a balanced cut the coefficient matrix multiplied by 16 is unitary, and each row and column has two nonzeros. Whenever two rows share a column they must share another, by orthogonality. Those two rows and two columns are then exhausted. This proves the rectangle decomposition. In each rectangle the products of the coefficients on the two diagonals have opposite phases. Indeed $a\bar c+b\bar d=0$ gives $(ad)/(bc)=-|d|^2/|c|^2$ for the rows $(a,b),(c,d)$.

The next two elementary counting lemmas use the attached integer polynomials. Here are their full specification and verification procedure. The machine-readable coefficients are in [dual.json](dual.json). [verify.py](verify.py) uses no solver. It checks all pointwise inequalities on the finite grids and evaluates their sums in exact arithmetic.

Use a block of $n$ positions with one designated symbol per position and further blocks of sizes $m_b$ each with two distinct designated symbols per position. Record the first match count $i$ and counts $(j_b,k_b)$ for the two symbols in each other block. Thus $0\le i\le n$, $0\le j_b,k_b$, $j_b+k_b\le m_b$. A key in the coefficient file lists the digits $e=(a,b_1,c_1,\ldots)$ of the basis term

$$
B_e=\binom ia\prod_h\binom{j_h}{b_h}\binom{k_h}{c_h}.
$$

All total degrees are at most four. For 512 times the original probability measure, or for counting measure on an index-two array, the sum of this term is exactly

$$
512\cdot4^{-\sum e}\binom na\prod_h\binom{m_h}{b_h}\binom{m_h-b_h}{c_h}.
\tag{11}
$$

This counts disjoint specified sites, each prescription having uniform mass. No symmetry of the given array is assumed. For each polynomial $P$ the verifier checks $P\ge s\,\mathbf 1_{\text{event}}$ at each allowed point, where $s$ is the signed multiplier. Negative $s$ gives a lower bound after summing and dividing.

**Lemma 1.** Two words at distance one or two cannot occur together at equality. Take the shared positions as the first block, and on the differing positions designate the two words' symbols. The event is a complete match to either word. For distance one, on all 24 count triples the multiplier is 210 and the sum is 336. For distance two, on all 42 triples the multiplier is 150 and the sum is 276. Thus in a counting array the number of the two words present is at most $8/5$ or $46/25$, respectively. The same certificates bound their joint mass in a general state after division by 512.

**Lemma 2.** An index-two array cannot contain four rectangle corners differing independently on two disjoint triples. Relabel the two fixed positions so their common symbol is 0. Within each triple independently relabel its two patterns as 000 and 111, possible because they differ at all three positions. Use block sizes $(2,3,3)$ and write the counts $(i,j,k,l,m)$ for the common zero count and the zero and one counts of the two triples. The four special rows have $i=2$ and each count pair in $\{(3,0),(0,3)\}$. Remove these rows. Every other row satisfies

$$
i+\max(j,k)<4,\qquad i+\max(l,m)<4 .
$$

Otherwise four of its symbols already occur on two of the removed rows, exhausting that bin. On the 180 remaining count profiles consider the event $(i,j,k,l)=(1,1,1,2)$ with $m$ unrestricted. After subtracting the four known rows from (11), the two polynomial certificates have multipliers $3,-3$ and sums $16,-16$ respectively. The number of remaining rows in the event would have to equal $16/3$, an impossibility.

## 4. Why distance three is also impossible

Suppose $x,y$ differ exactly on a triple $T$. Write $a=x_T$, $b=y_T$ and let $R$ be the five remaining positions. There are eight words with pattern $a$ on $T$. On these eight vertices put one matching for each position $j\in R$, pairing equal values at $j$. This is well defined because each four-position pattern occurs twice. Consider the connected component of $x$.

For each vertex $(a,v)$ in this component there is a companion $(b,v)$ in the support. This is true initially. If $(a,v)$ is paired with $(a,w)$ through $j$, the cut $(T\cup\{j\})\mid(R\setminus\{j\})$ has three corners, namely the two paired words and $(b,v)$. Hence $(b,w)$ is forced. This proves propagation. Moreover $c_{b,v}/c_{a,v}$ and $c_{b,w}/c_{a,w}$ have opposite phases by row orthogonality. Therefore the component is bipartite.

No two of its vertices can be paired through two positions. Such vertices would differ on at most three positions, hence exactly three by Lemma 1. Together with their companions they would violate Lemma 2. Thus this component is a *simple* 5-regular bipartite graph on at most eight vertices. It would need at least five vertices on each side. This contradiction proves the distance claim.

Now take any triple and any fixed symbols on it. Its eight-vertex graph is simple 5-regular by distance at least four. It is connected (each component would have at least six vertices) and has an odd cycle by the same bipartite count. Along each edge the two probabilities sum to $1/256$. Alternation around an odd cycle forces $1/512$ for every vertex, proving uniform modulus.

## 5. The unused antipodes

Fix $x$ in the support, and let $N_d$ count the words at distance $d$ from it. We have $N_0=1$, $N_1=N_2=N_3=0$. Counting agreements gives $\sum_d N_d\binom{8-d}{t}=512\binom8t4^{-t}$ for $0\le t\le4$. In decreasing order of $t$ this gives

$$
(N_4,N_5,N_6,N_7,N_8)=(70,112,112,176,41).
$$

For every four-set $S$ there is one neighbor of $x$ differing precisely on $S$. The cut pairs it with the complementary neighbor to make a rectangle whose opposite corner $z$ differs everywhere from $x$.

Suppose two distinct cuts give the same $z$. In the binary box spanned by $x,z$, encode a word by the set of coordinates on which it agrees with $z$. We now have the pairs $\varnothing,[8]$, $S,S^c$ and $T,T^c$. Minimum distance forces $|S\triangle T|=4$. Across the cut given by $S\triangle T$ the last four words themselves form a rectangle, with diagonals $(S,S^c)$ and $(T,T^c)$. Their two diagonal products must have opposite phase, yet each has phase opposite to the product for $(\varnothing,[8])$. This is impossible. Hence exactly 35 distinct distance-eight words are used.

Fix a site and a symbol different from its symbol in $x$. Let $u_d$ count distance-$d$ words with that symbol at the site. Then $\sum_d u_d\binom{8-d}{t}=128\binom7t4^{-t}$ for $0\le t\le3$. Elimination gives $u_8=u_4+2$. The 35 opposite corners use the selected symbol exactly $u_4$ times, because each four-set containing the chosen site supplies its neighbor's symbol to exactly one such corner. This proves the remaining balance assertion.

## 6. A one-term excess

Apply [Beasley, Brualdi and Shader, Theorem 2.2 of *Combinatorial Orthogonality*](https://link.springer.com/chapter/10.1007/978-1-4613-8354-3_11) to the connected unitary components in any balanced cut, as in Section 3. At total support $513=2\cdot256+1$ the sum of the component excesses over twice their order is one. Each excess is nonnegative by the two-entry row minimum. A component of order at least three already contributes at least two, whereas a component of order two is full and contributes zero. Thus a total excess of one is impossible.

The following elementary check gives the same exclusion. For support 513 every cut has one row of degree three and one column of degree three. All others have degree two. For the three columns of the exceptional row, the number of remaining incident entries is three or four. Any other row meeting them must use exactly two such entries, so the number must be four. The resulting two degree-two rows meet in at least one column. They cannot meet in exactly one by orthogonality, and identical pairs would require two degree-three columns. Thus 513 is excluded.

This leaves support 512 subject to the stated restrictions, and supports of size at least 514. The analysis is independent of stabilizer and affine ansatzes.

## 7. Separation from approximate solutions

For an arbitrary normalized pure state define $\Delta$ as the largest trace distance (one half the trace norm of the difference) of any four-party marginal from $I/256$. The following inequality holds in every local product basis. If the total probability outside a set of at most 511 words is $\tau$, then

$$
\tau+\frac{21}{10}\Delta\ \ge\ \frac{3}{2560}.
$$

In particular support at most 511 forces $\Delta\ge 1/1792$ on some cut.

To see this, first fix $z$ and draw a uniform random subset of four sites. For $r$ matches to $z$ on that subset take the test $h(0)=h(1)=0$, $h(2)=1/60$, $h(3)=-1/10$, $h(4)=1$. Conditional on the full word having $j$ matches, the hypergeometric mean of $h$ is $g(j)/1120$, checked for all nine $j$ in the script. Its uniform four-site mean is $7/2560$. A basis measurement has total variation error at most the trace distance. The oscillation of $h$ is $11/10$, so any one word has probability at most $7/2560+(11/10)\Delta$. In any fixed four-site cut, at least one of the 256 bins contains at most one selected word. Its total probability is at least $1/256-\Delta$ and at most $7/2560+(11/10)\Delta+\tau$. This proves the inequality.
