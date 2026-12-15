# Five genuine seven-party facets and a way to extend them to arbitrary odd size

Denis Titov · Independent researcher

We use static graph-cut entropies. As usual $N$ excludes the purifier. An entropy term is one unordered nontrivial split of the $N+1$ terminals. Orienting a split either way leaves its entropy unchanged.

**Results.** The five inequalities in Section 1 define distinct genuine facets at $N=7$. Each admits extensions to all odd $N\ge7$. Counting distinct split-size profiles of 27 explicit extensions gives at least 20 inequivalent facets at $N=9$, 24 at $N=11$, and **26 at every odd $N\ge13$**. The count concerns the construction itself. It is not a count of orbits absent from all other work.

## 1. Seven-party inequalities

In the following display each word stands for its entropy and juxtaposed words separated by spaces are summed. The purifier is O and the seven parties are A through G. Each line pair gives one inequality.

~~~text
1   ACD ADE ADF CDE ABCD ABCF ABCG BCDG
 >= AD AF CD DE ABC BCG ACDE ABCDF ABCDG

2   CDF ABCF ABEF ACDE ACEF ADEG CDEG
 >= AE CD CF ABF DEG ABCEF ACDEF ACDEG

3   ADE CDE ABCF ABEF ACDF ACEF ACFG CDFG
 >= AE CD DE ABF ACF CFG ABCEF ACDEF ACDFG

4   ABCE ABCF ABDF ABDF ABEF ADEF ADFG BDFG BCDF
 >= AE BC ABF ADF BDF DFG ABCEF ABCDF ABDEF ABDFG

5   ABCD ABCE ABCF ABCG ABDF ABEF ADEF BCDF BCDG
 >= AE DF ABC ABF BCD BCG ABCEF ABCDF ABDEF ABCDG
~~~

The repeated ABDF in line 4 is intentional. The side counts are $(8,9),(7,8),(8,9),(9,10),(9,10)$ with multiplicities. For lines 1 and 3 the numbers of negative splits having smaller shore of size two are 4 and 3 respectively. Of lines 4 and 5 only line 4 has a double coefficient. These are permutation invariants including exchanges of the purifier. Coefficient sum $-1$ fixes the scale.

The [five explicit certificates](submission/facets.json) contain a Hamming contraction and 126 independent saturating stars each. Their maps can also be regenerated from the construction below at $s=1$. Validity follows from the contraction argument of [Bao et al.](https://arxiv.org/abs/1505.07839). Independently of any numerical rank routine, the [unit coefficient-sum criterion](criterion.md) gives facetness.

## 2. How the seed inequalities were obtained

Start with the five-point cyclic inequality on ABCDE with auxiliary purifier O. To introduce F add

$$
T(X,Y,Z;D)=\sum_{J\subseteq\{X,Y,Z\}}(-1)^{|J|} S(D\cup J)
$$

with $(X,Y,Z;D)=(C,E,F;AB)$, where a block in $J$ is included in full. This gives the six-party seed

~~~text
BCD CDE ADE ABCE ABCF ABEF >= BC CD DE AE ABCDE ABF ABCEF.
~~~

For each row exchange the terminal in column 2 of the following table with O in the six-party seed, orient each split away from O, and then add $T(X,Y,G;D)$. Cancel equal terms.

| Row | Exchanged with O | X | Y | D |
|---|---|---|---|---|
| 1 | A | A | D | BC |
| 2 | C | A | C | DE |
| 3 | C | A | D | CF |
| 4 | D | A | B | DF |
| 5 | D | A | D | BC |

An alternating term preserves every terminal-pair equality since a given pair is insensitive to at least one of the three toggles. It need not preserve validity. The contraction checks are indispensable. The starting point and motivation are the odd cyclic construction and the [tripartite organization of inequalities](https://arxiv.org/abs/2609.22504v2).

## 3. Path extension lemma

Take a seed with exactly one more right than left term, balanced on every pair vector. Use unit terms, with repetitions for higher integer coefficients. Assume its terminal words on the left are distinct, with no left-right cancellation. Suppose two special left columns have oriented shores $X,Y$, and the last two right columns can be oriented as $Y\setminus X,X\setminus Y$, respectively. Move those columns to the end on each side. Assume

* $X\cap Y=\{v\}$, both differences are nonempty, and some terminal is outside $X\cup Y$,
* $d$ is a chosen terminal in the symmetric difference,
* there is a finite map with the conditions in Section 4.

The other columns are the core, $b$ on the left and $b+1$ on the right. Replace the two special columns on each side by a path of $2s$ columns, $s\ge1$. A copy of a terminal inherits its core words. Use these left path words.

| Old label | New rows | Left path |
|---|---|---|
| outside $X\cup Y$ | unchanged | $0^{2s}$ |
| in $X\setminus Y$ | unchanged | $(10)^s$ |
| in $Y\setminus X$ | unchanged | $(01)^s$ |
| $v$ | $V_j$, $1\le j\le s$ | $(10)^{j-1}11(01)^{s-j}$ |
| extra copies of $d$ | $D_i$, $1\le i<s$ | $(01)^i(10)^{s-i}$ |

Retain the original $d$ in its difference row. For the right path complement each nonzero word bit by bit, and leave the zero words zero. This adds $2(s-1)$ terminals. Pair balance persists. For two active (nonzero path) terminals, the path distances on the two sides are equal. This also held in the seed. Against an inactive row the difference of path weights is 2 for a $V_j$, and 0 otherwise, exactly as for the original row it copies. The cores do not change.

The new nonalternating active paths are distinct by the position of their unique adjacent pair of ones. All other distinctions follow from the seed, so the left labels remain distinct. To see that cancellation is impossible, compare a core column with the path at a chosen pair of positions $2j-1,2j$. Restrict to the old rows with $V_j$ representing $v$ and the original $d$ representing itself. This gives the old column comparison. Core-core comparisons also reduce to the seed. Between path columns, complementary equality is excluded by an inactive terminal. A left odd column can equal only a right even column, by the two difference rows. On $V_j$, left odd column $2i-1$ is 1 for $j\ge i$, and right even column $2l$ for $j>l$. Equality requires $i=l+1$, and $D_l$ then distinguishes them. For left even $2i$ versus right odd $2l-1$ the tests on $V_j$ are $j\le i$ versus $j<l$. Equality requires $l=i+1$ and $D_i$ distinguishes them. This also covers $s=1$ since no such neighboring pair then exists.

## 4. The finite map and proof of validity

The input to the finite map consists of the core bits and a state. The states are two flags $a,b'$ in the nonempty-path case, or one additional state for the all-zero path. The output has the right core bits and two endpoint marks. Use low bits for the core on both sides, first core column least significant. Number inputs by the core integer plus $2^b q$ where $q=a+2b'$ or $q=4$ for the all-zero state.

Require the following finite conditions.

1. Single core flips at fixed state and single flag flips in the two-flag case cost at most one output bit. Moving between state 4 and either 1 or 2 at fixed core also costs at most one.
2. The original terminal rows with left special bits $00,10,01,11$ use states $4,2,1,0$, respectively. On their left cores the map must give their right cores and the original pair of special right bits.
3. State 3 on the core of $d$ must return its right core and two set endpoint marks.

For a general nonzero input path use the parities of the leading and trailing zero runs as the flags. Put the two returned marks at the first and last output positions. For each internal run of zeros of odd length put a one at its first position. Set the other interior bits to zero. This reproduces all terminal rows by the isolated zeros in their active words, with state 3 on the extra $D_i$.

To prove contraction consider insertion of one bit into a zero run, changing a zero to a one. If internal, let $l,r$ be the remaining lengths. When both are even the old mark disappears. When both are odd it stays and one new mark appears. When just one is odd there was no mark and one appears. If the run was exterior and the new internal piece is odd, the endpoint parity stays unchanged and one internal mark appears. Otherwise only that flag changes at the input of the finite map. The first one in an empty path leaves runs with total odd length, a permitted change from state 4. A core flip invokes condition 1 with the interior marks fixed. These are all cube edges.

Assign the input bits at each graph vertex according to its side in chosen minimum left cuts. The map yields admissible right cuts. Summing the contraction over weighted graph edges and then minimizing right cuts proves validity. The coefficient sum stays $-1$ and the pair equalities hold. The [rank criterion](criterion.md) now proves facetness for every $s$.

## 5. Certificates and counting the extensions

[boxes.json](boxes.json) gives 27 choices with their complete tables. Point masks use bits 0 through 7 in ABCDEFGO order. Each record gives the seed number, $X,Y$, the left and right cores in order, the index of $d$, and the table. The finite hypotheses above require only 41,600 edge comparisons in total. [inflate.py](inflate.py) checks the hypotheses, projects each seed back to the five stated inequalities, and additionally tests every full map edge for $s=1,2,3$.

Here is the finite counting argument, including its tail. Set $t=s-1$, so $N=7+2t$. Record the sorted smaller-shore sizes on each side, with multiplicities. The smaller-shore size of a core column originally of size $a$ is

$$
\min(a+j t,\ 8-a+(2-j)t),\qquad j=|\text{column}\cap\{v,d\}|.
$$

Each of the two path column types on each side has size $a+t$ in the chosen orientation, repeated $t+1$ times. Indeed the odd left column in pair $i$ contains $s-i+1$ of the $V$ rows and $i-1$ of the added $D$ rows, in place of the old single $v$. The even one contains $i$ and $s-i$ respectively. The right path follows by complement within the active set. Thus the four path sizes are explicit too.

Direct counting by the routine `profile` gives 4 profiles for $t=0$ (the doubled coefficient separates the fifth), 20 for $t=1$, 24 for $t=2$ and 26 for each $3\le t\le11$. For $t\ge 11$ the possible smaller sizes are constants at most 7 or $t$ plus constants from 1 to 4. These two groups are disjoint. Within either group, the multiplicity of any given type on either side is an affine function of $t$ with intercept between 0 and 10. Two such functions that differ at 11 cannot meet at any larger integer, since a nonzero integer slope difference has magnitude at least one. The 26 distinct profiles at 11 therefore stay distinct. This proves the claimed lower bounds without assuming that equal profiles imply equivalence.

The five seven-party results can be tested for novelty against the benchmark reference separately. No enumeration of all facets, priority over other submissions, or completeness of any larger cone is asserted.
