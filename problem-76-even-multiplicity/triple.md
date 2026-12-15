# Quadratically many inequivalent genuine facets at each even size from eight

Denis Titov · Independent researcher

**Theorem.** At $N=8+2T$ parties, for every integer $T\ge0$, the construction yields at least
$$Q(T)=\binom{T+1}{2}+\lfloor T/2\rfloor+1$$
inequivalent genuine facets. The [single generator](proof.md) covers six as well. We do not add its count to this bound. The argument here requires only a 500-entry table with 2,300 edge checks and 12 prescribed rows. This is a mathematical extension, separate from the single generator and five certificates in the submission.

## 1. Slots and parameters

The certificate [triple.json](triple.json) consists of an initial number $n$ of parties, two lists of core split masks, three triples $(X,Y,d)$ and one finite map. Masks have bits numbered from 0 through $n$, including the purifier at $n$. A mask denotes a shore of a split, so the orientation is immaterial. A triple adds $X,Y$ to the left and $Y\setminus X,X\setminus Y$ to the right in that order. The intersection $X\cap Y$ consists of one point $v$. Each difference and the exterior are nonempty, and $d$ is the index of a point of the symmetric difference. The three pairs $\{v,d\}$ are disjoint.

Let $(a,b,c)$ be any three nonnegative integers, $T=a+b+c$. In the corresponding slots take $s=1+a,1+b,1+c$ respectively. For each slot replace its two columns on each side by $2s$ columns. In this slot replace $v$ by $s$ copies $V_1,\ldots,V_s$ and add $s-1$ copies $D_i$ of $d$ while keeping $d$. Copies inherit the parent's core bits and the **ordinary** word of their parent in every other slot. This is well-defined since the three pairs are disjoint. Use these left words in each slot.

| Point | Left word |
|---|---|
| exterior | $0^{2s}$ |
| ordinary in $X\setminus Y$ | $(10)^s$ |
| ordinary in $Y\setminus X$ | $(01)^s$ |
| $V_j$ | $(10)^{j-1}11(01)^{s-j}$ |
| $D_i$, $1\le i<s$ | $(01)^i(10)^{s-i}$ |

On the right complement each nonzero word and leave zero words zero. The core masks retain their original orientations. Each column now stands for one entropy. The inequality sums the left columns with coefficient $+1$ and the right columns with coefficient $-1$. There are $N=n+2T$ left columns, $N+1$ right columns and $N+1$ terminals.

## 2. Checks on the cuts

All seed tests here involve only the listed integer masks. The left terminal words are pairwise different at the seed. The left and right Hamming distances agree for each pair. No column is trivial and no left split occurs on the right, even in complementary orientation. The checks can be made by [triple.py](triple.py) with parameters $(0,0,0)$.

Pair balance persists. For two active rows (nonzero words) in a given slot both words are complemented, so that slot contributes zero to the distance difference. For an active and an inactive row the difference is two on $V_j$ and zero otherwise, just as for their parents. Two inactive rows contribute zero as well. This proves pair equality after summation, also for a pair with the same parent.

A $V_j$ has weight $s+1$ in its slot, and its adjacent 11 locates $j$. A $D_i$ has weight $s$ with adjacent 11 at positions $2i,2i+1$ (one-based), distinguishing it from every ordinary alternating word and locating $i$. Other slots only add ordinary words on those rows. Remaining distinctions follow from the seed. Thus all terminal signatures differ.

In each slot select any column pair $2i-1,2i$ and retain $V_i$ for $v$, independently across slots. Restricting to these old rows with all original $d$'s restores each selected pair and the core to the seed. This rules out triviality and cancellation across different slots or with a core term. In a single slot a left column and a right column cannot be complements because both vanish on an exterior row. By the two difference rows only opposite parities could agree. On $V_j$ the left odd column $2i-1$ tests $j\ge i$, while the right even column $2l$ tests $j>l$. Equality requires $i=l+1$, contradicted by $D_l$. For left even $2i$ and right odd $2l-1$, the tests are $j\le i$ and $j<l$. This requires $l=i+1$, contradicted by $D_i$.

## 3. A finite proof for all lengths

Let $h$ be the number of left core bits. The domain of the finite table is a core $h$-cube times three copies of a five-vertex graph. A nonzero path word has state $q$ equal to the parity of its leading zero run plus twice the parity of its trailing zero run. The zero word has state 4. The six undirected edges are $01,02,13,23,14,24$ in each state graph. With first bit least significant, the table index is

$$
u+2^h(q_1+5q_2+25q_3)
$$

where $u$ is the left core integer. Output bits in increasing order give the right core of length $h+1$, then the two endpoint marks for each slot in order. The finite checks are these.

1. On a core edge at fixed states, or a single state edge at fixed other entries, the two outputs differ in at most one bit.
2. On each old point use the original core, and states $4,2,1,0$ for left pairs $00,10,01,11$ respectively. The output gives the right core and the two original right bits for each slot.
3. For each of the three $d$ rows also use its own state changed to 3. Its right core and other slot marks must be unchanged, with both marks in its own slot set to one.

For each expanded input place the returned marks at the path endpoints. In each slot also mark the first position in each internal odd run of zeros between ones. All other interior bits are zero. The nonzero terminal words have only isolated zeros. Thus these checks reproduce every required word, including $V_j$ in state 0 and $D_i$ in state 3.

This map contracts. It suffices to check one flip. Only the table can change on a core flip. Orient any path flip as an insertion of a one. For an internal zero run let $l,r$ be the remaining lengths. If both are even the old mark disappears. If both are odd it stays and one mark appears on the right. If exactly one is odd, one mark appears where there was none. The state stays fixed. For an exterior run, if the new internal piece is odd it gains a mark while the exterior parity stays fixed. Otherwise only the exterior parity flips. The first one on an empty path leaves exterior lengths of opposite parity, a permitted edge from state 4. Consequently the total cost across *all* slots and the core is at most one.

Take any minimum left cuts of any nonnegatively weighted graph. Their vertex membership words map to feasible right cuts with the prescribed terminal memberships. Edgewise contraction bounds the sum of these cut costs by the left sum. Minimization on the right proves the inequality. Pair balance and coefficient sum $-1$ now give a genuine facet by [the criterion](criterion.md).

## 4. Counting modulo permutations and change of purifier

On each side record the sizes of the smaller shores, with multiplicity. These are invariants of the ray because there is no cancellation, the scale is fixed by the coefficient sum, and a permutation preserves unordered split sizes. We only use the implication from different profiles to inequivalence.

To verify all counts below directly, an ordinary core mask $g$ of initial size $m$ has size
$$
m+\sum_{j=1}^3 t_j |g\cap\{v_j,d_j\}|,\qquad (t_1,t_2,t_3)=(a,b,c).
$$
For a slot mask replace the factor $|g\cap\{v_j,d_j\}|$ by 1 for its own slot, and count the column type $1+t_j$ times. In fact the odd left column at pair $i$ contains $s-i+1$ rows of type $V$ and $i-1$ of type $D$, and the even left column contains $i$ and $s-i$ respectively. This replaces the original one $v$ by $s$ rows in each column. On the right, complement inside the active set, whose size increased by $2t_j$ from this slot. In every case take the smaller of the resulting size and its complement.

The seed core masks are $[41,206]$ and $[33,9,207]$. The three slots are $(15,472,1),(25,199,7),(156,370,2)$. On the **right** the smaller sizes are as follows.

| Source masks | Size | Multiplicity |
|---|---|---|
| 33, 9, 207 | $2+b$, $2+a+b$, $3+c$ | one each |
| 464, 198 | $4+T$ | $a+b+2$ |
| 7, 140 | $3+T$ | $a+c+2$ |
| 24 | $2+T$ | $b+1$ |
| 354 | $4+a+c$ | $c+1$ |

If $b>0$ the multiplicity of $4+T$ is $T-c+2$. This gives $c$. Summing the size column with its multiplicities gives
$$
6+T+(T+3)(7+2T)-b(c+1).
$$
Thus $b$ and then $a$ are determined. There are $T(T+1)/2$ such triples.

Include also $b=0$ with $2c\ge T$. The multiplicity of $4+T$ is now $T+3$, distinguishing these cases from all earlier ones. After stripping the fixed multisets of $4+T$, $3+T$, $2+T$ (respectively $T+3,T+2,1$ copies) and one further 2, the remaining two sizes are $2+a,3+c$. As $a\le c$, they recover both parameters unambiguously. This adds $\lfloor T/2\rfloor+1$ cases, proving the bound.

## 5. Reproduction and limits

Run `python3 triple.py` with assertions enabled. It checks the entire finite table, generates the terminal columns and checks the smaller-shore formulas through $T=11$, expands all cube edges for every triple through $T=2$, and checks the selected signatures also at $T=46$. The proof for arbitrary $T$ is analytic. This is a lower bound within one construction. It gives neither an enumeration of the cone nor a count of previously unpublished inequalities.
