# Minimum logical supports and the leading decoding loss of the 360-qubit bicycle code

Denis Titov · Independent researcher

[Problem 3](https://openrsi.foundation/openrsi-physics/#task-ctl-bb360-v2) · [Reproduction](README.md) · [Search](layers.cpp) · [Counts](checks.txt)

## 1. Statement and scope

Use the CSS code of [Bravyi et al.](https://arxiv.org/abs/2308.07915), with 360 physical and 12 logical qubits. Ignore global Pauli phases. A *word* below is a binary support. A nontrivial X logical is a word in the kernel of the Z checks, outside the row space of the X checks. Two X words of equal syndrome are equivalent when they differ by that row space.

**Result 1 (finite, computer-assisted).** The distance is 24. There are exactly 28,590 nontrivial X words of weight 24. They form 161 translation orbits and represent 399 distinct nonzero logical X classes. The number of classes containing a given number of minimum words is

| Words per class | 5 | 10 | 25 | 30 | 40 | 500 |
|---|---:|---:|---:|---:|---:|---:|
| Classes | 12 | 36 | 144 | 27 | 144 | 36 |

There is a disjoint Z copy. No mixed Pauli logical has weight 24. Thus 57,180 supports cause uncorrectable erasures at the minimum size. For independent erasures of probability $e$, the probability that the erased set does not admit perfect recovery is $57180 e^{24}+O(e^{25})$.

**Result 2.** Consider one round of independent bit flips, each of probability $p$, with the full syndrome known perfectly. For optimal logical-class decoding the probability of any logical failure is

$$
P_{\rm fail}=26{,}528{,}785{,}860\ p^{12}+O(p^{13}).
$$

If the decoder chooses uniformly among minimum-weight physical corrections, its coefficient instead is $9455187535251074/323323$. Choosing the most numerous class among minimum-weight explanations saves about 9.284 percent of that leading loss. For independent depolarization of total probability $p$ per qubit (each nonidentity Pauli has probability $p/3$), optimal logical decoding has leading term

$$
 2\cdot26{,}528{,}785{,}860\,(p/3)^{12}.
$$

These are asymptotics at fixed block length as $p$ tends to zero. No claim about noisy extraction circuits or a finite-noise threshold is intended. The evidence for the lower bound is a reproducible finite enumeration. The official upper-bound file certifies only one logical word. Priority for the distance is not claimed.

## 2. Five layers

Coordinates are $(b,i,j)$ with $b=0,1$, $i$ modulo 30 and $j$ modulo 6. Use lexicographic numbering from zero. The seed X check has positions $54,1,2,183,330,336$. All translates give the X checks. Swapping blocks and negating both coordinates gives the Z checks. The verifier constructs both, checks orthogonality and obtains ranks 174. Every column is in three Z checks, so X kernel words have even weight.

Index syndrome checks by translating the dual seed by their **positive** coordinates. A bit in block zero changes syndrome positions shifted by $(0,3),(25,0),(26,0)$ from it. A bit in block one changes positions shifted by $(9,0),(0,1),(0,2)$. Group the syndromes by $i$ modulo 5. Inside each group use coordinates $(r,j)=(i\bmod 6,j)$ on a six by six torus. The two residues specify $i$ uniquely. In layer $t$ group the following two sets of bits.

* The array $u$ has block zero, $i=t\pmod5$, indexed at $(i+2,j)\pmod6$.
* The array $v$ has block one, $i=t+1\pmod5$, indexed at $(i+3,j)\pmod6$.

Write $R_{a,b}$ for shifting a point by $(a,b)$ on the small torus. Over the binary field set

$$
 N=R_{-2,3}+R_{-1,0},\quad M=R_{-3,1}+R_{-3,2}.
$$

Layer $x=(u,v)$ contributes to precisely two possible syndrome groups. Its contributions at $t$ and $t+1$ are

$$
 S(x)=Nu+v,\qquad T(x)=u+Mv.
$$

This follows by substitution. The Python verifier tests all 360 columns directly. A five-layer word has zero syndrome exactly when $T(x_t)=S(x_{t+1})$ around the ring.

For prescribed $S=s,T=t'$ put $W=I+MN$. Then

$$
 Wu=t'+Ms,\qquad v=s+Nu.
$$

The 36 by 36 map $W$ has rank 28. Eight free bits give 256 completions whenever the right side is attainable. The weights of the zero-boundary kernel, obtained by eliminating the columns of $W$ and enumerating all combinations, have multiplicities $1,81,96,72,6$ at weights $0,32,36,40,48$ respectively. In particular no two completions can both have weight below 16.

**One global test.** Work in the quotient by the image of $W$. The shifts commute and so $M$ preserves that image. Every step sends the class of $s$ to the class of $Ms$. Thus the starting boundary must satisfy $(I+M^5)s\in\operatorname{im}W$. Conversely, once that test passes and the first four layers satisfy the local matching conditions, the last right side $t'+Ms$ lies in the image. This justifies using a linear right inverse on the image for the last layer. The inverse is tabulated in four nine-bit chunks for each input and XORed. Every emitted closed record is checked at all five junctions.

## 3. Exhaustion

1. Generate every cyclically lexicographically least tuple of five nonnegative weights of even sum at most 24. Rotation is allowed since shifting $i$ by 6 advances one layer and preserves both small coordinates. Its first weight is at most four. Enumerate all 72-bit roots of that weight passing the global test. The full pass uses every such root.
2. Grow a contiguous interval of assigned layers. When extending forward, $s$ is already known. Choose $u$ freely and set $v=s+Nu$. The two targets of a single bit of $u$ differ by $(1,3)$, of order six. The choices split into six disjoint six-cycles. For each cycle enumerate all 64 assignments and their exact costs, including the forced $v$ bits there. The choices of distinct cycles have disjoint support in both blocks. Backward extension uses $v$ free, $u=t'+Mv$, and cycles of step $(0,1)$. A suffix lower bound is the sum of the least remaining cycle costs. At the last cycle the cost must fill the remaining budget exactly.
3. Of the two neighboring layers extend the lighter one first. This order only affects runtime. A prefix tree stores side and weight for three extensions and a mask of allowed final weights. The four assigned layers determine both ends of the last one. Check the 256 possibilities from Section 2 against that mask. Different descriptions sharing a prefix use exactly the same boundary data. All distinct full assignments are retained, with a row reduction against the original X checks to discard stabilizers.
4. A nonconstant tuple has five distinct rotations since five is prime. In the full pass multiply those totals by five. Constant tuples need no factor. The fast version also identifies roots under the 36 translations $(r,j)$, realized by translations of $i$ by multiples of five and arbitrary translations of $j$. It swaps tie direction, uses the bound $|S|+|T|\le 3|x|$ and can stop when a tested completion has weight less than 32 minus the largest allowed final weight. The distance between different completions proves this last shortcut. The full pass uses none of these extra reductions. The two passes share code.

[verify.py](verify.py) takes every emitted nontrivial record back to the 360 original coordinates, checks its syndrome and class again and closes the set under all 180 translations, deduplicating exact supports. The least integer mask in each orbit, with bit zero least significant, is in [orbits.txt](orbits.txt). Counts on the full pass include 59,694,795 X kernel words of weight 24, of which 28,590 remain outside the stabilizer. No lighter nontrivial record occurs. Binary reduction in the original coordinates gives the table in Section 1.

For any Pauli logical, some pure component is a nontrivial logical. Hence at weight 24 its support is the entire support. For each X representative, restricting the X check rows to those 24 columns gives rank 24. This rules out even a nonzero Z stabilizer component on that support. Translation and X/Z duality give all the other cases. The erasure statement now follows from the error correction condition. Products of errors on a specified erased set range over all Paulis on that set. Their compressions to the code are scalar exactly when there is no nontrivial logical supported there.

## 4. From supports to ambiguous syndromes

Below weight 12 all equally likely or lighter explanations of a syndrome are equivalent by distance. At weight 12 a conflicting explanation of weight at most 12 must have weight 12 too. The two supports are disjoint and their union is a minimum word. Conversely any complementary halves of a minimum X word have the same syndrome and different classes.

Build a graph with an edge for each unordered split of each minimum X word into halves of size 12. Within each ambiguous syndrome the graph is complete multipartite. Its parts are the stabilizer classes, and a vertex's degree equals the number of minimum words containing its twelve positions. If the part sizes are $g_1,\ldots,g_k$, put $m=\sum g_i$. This syndrome contributes $m-\max g_i$ failures to the leading optimal coefficient and $m-\sum g_i^2/m$ to the random minimum-pattern coefficient. Higher weights cannot affect this term. Equal largest parts give the same leading loss however ties are broken.

**Counting efficiently.** Fix a minimum word $x$. A half $p$ is contained in another word $y$ precisely when it lies in $x\cap y$. [ties.cpp](ties.cpp) adds one to the degree of all twelve-subsets of each such intersection, starting at one for $x$. For $q=x\setminus p$ this gives both degrees. Translation preserves the statistics, so process each representative once with its actual orbit size.

If the syndrome has two parts, the two degrees give the two sizes in reverse order. Divide the edge count by their product. Handle larger numbers of parts separately. There is a third part exactly when some $y$ in a different logical class intersects $x$ in one of its halves. Indeed, for a third error $r$ in that part, $y=p\cup r$ has that property, and $q\cup r$ does too. Conversely, if $p\subseteq y$ and the word classes differ, $x+y$ is nontrivial, so $|x\cap y|=12$ and $r=y\setminus p$ is in a third part. It suffices to consider the larger mask of the two halves. For each exceptional edge, collect all neighbors of either endpoint, including the endpoints themselves as neighbors of each other. This union is exactly the whole multipartite graph for the syndrome. Group by reduction modulo the X stabilizers and divide edge totals by $\sum_{i<j}g_i g_j$.

There are 360 syndromes of sizes $(1,1,1)$ and 720 of sizes $(1,1,4)$. Every other ambiguous syndrome at this weight has two classes. The [full histogram](syndromes.txt) has 25,285,157,400 syndromes, 61,962,447,120 incident patterns and 38,655,910,020 edges. The latter equals $28590\binom{24}{12}/2$. Merely counting edges would overestimate the leading loss.

Finally, for depolarization, two conflicting weight-12 errors must also have disjoint supports and their product has weight 24. Section 3 forces that product to be pure X or pure Z, hence the two errors themselves are pure and of the same type. Every further minimum explanation conflicts with at least one of those two and thus has the same type. The two disjoint copies and the factor $(p/3)^{12}$ give Result 2.

## 5. Independent check of the tie count given the shell

The small [second calculation](incidence.py) takes only the orbit list and, for comparison at the end, the reported histogram. It eliminates stabilizers using the opposite pivot order. Instead of classifying two-part and exceptional syndromes, it handles every split by the same rule.

Choose an **ordered** split $x=p+q$ and measure all classes relative to $p$. The words containing $p$ correspond bijectively to errors outside its class, by removing $p$. Their logical labels give the sizes of all these other classes. To find the size of the class of $p$, use the words containing $q$ whose label equals that of $x$. Removing $q$ from such a word gives precisely a neighbor of $q$ in the class of $p$.

For each orbit representative initialize two sets of candidates, respectively all words intersecting $x$ at least twelve times and the subset of those with label equal to that of $x$. Assign each position of $x$ to $p$ or $q$. Intersect the corresponding candidate set with the words containing this position. Merge prefixes exactly when the number assigned to $p$ and the two surviving sets agree, adding their integer multiplicities. Do not exceed twelve on either side. The eventual class sizes follow from the two sets by the previous paragraph. At most 8,607 distinct states occur at a step. Divide each total by twice the number of edges for its part sizes to remove ordering and repeated observation of a syndrome. The [check](incidence.txt) reproduces all 63 rows, including both three-part cases. This audit is conditional on shell completeness, which is the separate calculation in Sections 2 and 3.
