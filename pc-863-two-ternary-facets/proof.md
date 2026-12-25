# All bipartite local facets opposite two ternary measurements

## The classification

Bob has two settings, each with three outcomes. Alice has any finite nonempty list of settings with arities $k_i\ge2$, possibly unequal. Use the affine hull of the local polytope. Keep Bob's alphabet fixed. On Alice's side delete inactive settings and merge identical responses, as defined below. Exclude the single-event positivity inequalities for this reduction.

**Theorem.** There are exactly **114** reduced classes up to relabelling, with respectively **2, 29, 55, 28** classes on two, three, four, five active Alice settings. No reduced Alice setting requires more than four outcomes. Both the five-setting and four-outcome maxima are attained. Of the 114 classes, 113 attain equality over every Bob word and one misses one word. The list is `atlas.json`. The finite rank and enumeration computations supporting these counts are part of this proof.

To get a complete list for any specified Alice alphabet, take the following steps.

1. Inject the rows of each entry into distinct Alice settings of sufficient arity. At each such setting choose an arbitrary surjection from its actual outcomes onto the entries of the assigned row. Ignore unassigned settings.
2. Add single-event positivity $p(a,b|i,j)\ge 0$ for every setting pair and outcome pair. Keep the specified event a singleton.
3. For a list up to symmetries take the keys in Section 5. If the parties have identical scenarios also identify party transposes. Labelled counts omit this quotient.

Here and below, "reduced" is one-sided. For instance a grouping of Bob's three labels into two is retained. This convention avoids any need to invoke a two-sided lifting theorem. The result is a solved family within PC-863. General scenarios and the separate four-outcome Lean milestone remain outside the claim.

## 1. Scores on deterministic words

Write $b=(x,y)\in\{0,1,2\}^2$ in order $3x+y$, and let

$$ X_b=(1,[x=1],[x=2],[y=1],[y=2]). $$

Let $U$ be the space of functions on these nine words of the form $X_b c$, equivalently $u(x)+v(y)$. It has dimension five. An affine score on Alice words $a$ and Bob words $b$ is exactly

$$ F(a,b)=g(b)+\sum_i f_{i,a_i}(b),\qquad g,f_{i,j}\in U. \tag{1} $$

Set the first entry in each row to zero by shifting it into $g$. This is a unique parametrization, by varying one answer from the all-first word. Its homogeneous dimension is $d=5(1+\sum_i(k_i-1))$. Indeed the products of the two parties' constant and nonreference answer indicators are independent on the Cartesian product of deterministic words. Those products are the constant, marginals and joint probabilities, so (1) precisely represents the relevant affine functionals.

A nonzero nonnegative score defines a facet iff the linear space of scores vanishing on its zero words has dimension one. This is the rank criterion in homogeneous coordinates. In particular such a score cannot be a sum of two nonproportional nonnegative scores.

Each atlas record has a vector $z$ and rows $r_{ij}$ of nine-vectors. Use $F=z+\sum_i r_{i,a_i}$. To write a standard probability inequality take $g=z+\sum_i r_{i,0}$ and $f_{ij}=r_{ij}-r_{i,0}$. These functions are additive even when the separate $r_{ij}$ are not. For any additive $v$, use coefficients $v(0,0)$, $v(x,0)-v(0,0)$ and $v(0,y)-v(0,0)$ for $x,y=1,2$. For $g$ use the constant and Bob marginals. For $f_{ij}$ multiply by Alice's indicator of outcome $j$ at $i$ and use Alice marginals and joint probabilities.

## 2. Restrict to the words that attain equality

Put $z(b)=\min_a F(a,b)$ and $T=\{b:z(b)=0\}$. At a facet the rows $X_T$ span dimension five. Otherwise a nonzero $u\in U$ vanishes on $T$, so $u$ and the product of $u$ with a nonconstant Alice answer indicator are independent vanishing scores.

On $T$ subtract the minimum in each row, pointwise in $b$, giving nonnegative $r_{ij}=f_{ij}-\min_l f_{il}$. Their row minima vanish and $F$ is their sum there. At each $b\in T$ the tight choices are exactly a Cartesian product of the zero columns in each row. Write $n=|T|$, $h=n-5\le4$. Take any rank $h$ matrix $D$ with kernel equal to the column space of $X_T$. Its columns are indexed by $T$. Then

$$ Dr_{ij}=d_i\quad\text{independent of }j,\qquad \sum_i d_i=0. \tag{2} $$

Conversely (2) suffices for the sums to extend uniquely to (1). The sum with all first answers and all single answer differences are restrictions of functions in $U$. Extend using any five independent rows. Check that the minimum over Alice is strictly positive at each omitted $b$. To compute it extend each column by the same linear interpolation rule and sum their row minima. This works because interpolation is exact on every sum. Renormalizing by these minima gives the stored columns on the full grid.

**Vanishing space.** Replace each $r_{ij}$ on $T$ by an arbitrary signed vector supported on its positive positions, retaining (2) with variable right sides. The resulting linear space is isomorphic to the vanishing space of $F$. In one direction the sums extend as above and vanish on each tight product. Conversely in any vanishing score all original tight choices have identical row value at a given $b$, by varying just that choice. Subtract this common value in each row. The residual constant is zero there, and this gives the required supported vectors. They are unique because changing one answer from a tight word reads out that vector coordinate. No condition arises from a word outside $T$.

## 3. The exceptional ray and reduction

Let $S_{ij}$ denote a column support on $T$. If some $D_{S_{ij}}$ has dependent columns, a nonzero vector supported there is in $\ker D$. Using only this vector at that outcome gives a vanishing score of the form $[a_i=j]u(b)$, with $u\in U$. A facet must be proportional to this score. Orient it so $u\ge0$. Any such $u(x,y)$ decomposes as the sum of two nonnegative one-variable functions by shifting their minima, hence as a nonnegative sum of individual outcome indicators. Extremality leaves just a single event on Bob's side. Conversely, for such positivity all Bob words are covered. Any vanishing score can involve only the selected Alice answer, multiplied by an additive function supported on one Bob row or column, a one-dimensional space. This proves the exceptional case and covers $h=0$.

Otherwise every support is independent. Hence $d_i=0$ forces all columns in the row to vanish on $T$, and all answer differences vanish globally. Delete that row. Identical columns on $T$ have identical differences globally and can be merged. Inverting either operation preserves the vanishing dimension. Indeed new inactive columns have empty support, and a duplicate on an independent support is forced to agree with its original by (2). At an active setting at least two distinct columns remain, since their pointwise minimum is zero.

Define

$$ V_i=\bigcap_j\operatorname{span}(D_{S_{ij}})\subseteq\mathbb Q^h. $$

All rank computations can use rationals since the defining matrices are rational. Scalar extension gives the same dimensions over the reals. On an independent support a preimage of $d_i$ is unique. Consequently the vanishing dimension is the nullity of

$$ \bigoplus_i V_i\longrightarrow \mathbb Q^h,\qquad (d_i)_i\longmapsto \sum_i d_i. \tag{3} $$

We need nullity one, a nonzero component at every retained setting and positive coefficients on each chosen support. Thus $2\le m\le\sum_i\dim V_i\le h+1\le5$ for the active row count $m$. The setting bound agrees with the fixed-party bound of Zambrini Cruzeiro and Gisin. The main computation below identifies the actual columns for arbitrary Alice arities.

## 4. Finite enumeration and a second search

`generate.py` follows Sections 1–3. There is no user-supplied bound on how many distinct answer columns to try.

* Take each $T$ of size 6 through 9 up to the 72 Bob permutations, requiring rank five. Compute $D$ by a nullspace. List every independent subset of at most $h$ columns including the empty one. Record each span by the canonical row space of its annihilator.
* Close under intersections by summing annihilators. Four rounds suffice since an irredundant intersection drops dimension at every step and $h\le4$. A basis of columns exists, so intersecting with the full space also allows fewer rounds. For a line one may first discard it if neither orientation admits any row in the next test. Positive rescaling preserves that test.
* Enumerate multisets of nonzero spaces with total dimension at most $h+1$ and at least two members. Keep the one-dimensional kernels in (3) with no zero component. Test both signs.
* For a specified $d_i,V_i$, list every independent support whose span contains $V_i$, solving for the unique coefficients representing $d_i$. Require strict positivity on the support. Test **every subset** of two or more distinct solutions. The supports must have empty common intersection (a zero in every coordinate across the row), and their spans must intersect in exactly $V_i$. No other columns are possible.
* Take every combination of accepted rows. Apply the strict outside-$T$ test in Section 2 and canonicalize the zeros. Conversely each retained score is nonnegative, with exactly its prescribed tight products. Sections 2–3 prove its facet rank. All computations use integers and rational numbers.

A second implementation, `trees.py`, runs **all** full-rank $T$ without first reducing by symmetry. Regard the nine grid positions as edges of $K_{3,3}$. A set determines an additive function iff it spans a connected graph on all six vertices. After changing signs on the right part the evaluation matrix is an incidence matrix, with one redundant dimension removed. Its five-edge bases are precisely spanning trees.

Take the last tree in $T$ as a frame and represent heights by a vector $Y$ supported on the $h$ remaining edges of $T$. For each possible tree $E$ in $T$, subtract the unique additive interpolant of $Y$ on $E$, finding its potentials along the tree. These residuals exhaust the independent-support columns. Indeed a support is independent for $D$ iff no nonzero additive function on $T$ is supported there, iff its complement contains a tree. With those tree zeros the representative is unique. The extra zeros impose linear equations in the height coordinates. Their span is the annihilator of the allowable space. The code generates all such spans by adjoining possible zero equations. For a one-dimensional space it need only require that some orientation admits at least two columns whose combined zeros cover $T$. It eliminates the last height using the sum constraint, solves the remaining equations, tries both signs, and independently selects all compatible residual subsets. The residuals can be evaluated even off $T$ by taking $Y=0$ there, since the heights balance and their sum is additive. Both searches use the same mathematics. Only the final orbit comparison calls the second checker’s canonicalization.

| Size of $T$ | Full-rank labelled $T$ | Reduced classes first appearing |
|---|---:|---:|
| 6 | 78 | 0 |
| 7 | 36 | 0 |
| 8 | 9 | 1 |
| 9 | 1 | 113 |

Both searches give exactly the same key set. Entry 92 (one-based) in the file is the exceptional eight-word class. Its missing word is $(2,2)$, with minimum slack 1 in the supplied normalization.

## 5. Equivalence, validation and examples

For each answer store the nine-bit mask of words in $T$ where that answer is tight. The union within any row recovers $T$ and the masks recover all tight products. Two facets with the same tight vertices agree up to positive scale by the rank criterion. Permute the grid by the 72 Bob relabellings, sort masks within each row, sort rows as tuples (length travels with each row), and take the lexicographic minimum. For a fixed profile this exactly accounts for Alice outcome permutations and setting relabellings respecting arity. At $(3,3)$ for Alice, also reconstruct the tight products with parties exchanged and minimize over both keys.

The separate checker `check.py` verifies nonnegativity, vanishing row minima, primitive normalization, additivity of the base and every difference, inequivalence and facet ranks. For each tight product, it uses a reference word and all changes of a single answer within that product. These span its homogeneous rows by additivity in Alice's answer indicators. Rank $d-1$ modulo 1000003 gives a lower bound over the rationals, and the checked nonzero affine functional gives the opposite bound.

For labelled counts, before identifying party exchange, the order of the party-preserving group is $72\prod_s m_s!\prod_i k_i!$ where $m_s$ is the number of Alice settings of size $s$. The stabilizer is the number of Bob permutations that preserve the sorted key multiplied by the factorials of identical row multiplicities and the factorials of identical mask multiplicities within each row. For a stabilizing grid permutation these factors count all compatible bijections. Summing orbit sizes before party exchange counts every labelled facet once. An unused row has every mask equal to the mask of $T$.

Examples from the actual lists, including positivity, with Bob fixed at $(3,3)$.

| Alice arities | Classes | Labelled facets |
|---|---:|---:|
| 2,2,2,2,2 | 10 | 166,380 |
| 3,3 | 4 | 1,116 |
| 3,3,3 | 38 | 793,854 |
| 3,3,3,3 | 161 | 70,073,496 |
| 3,3,3,3,3 | 290 | 1,283,024,970 |
| 2,3,4 | 107 | 422,622 |
| 4,4,4 | 342 | 145,186,992 |
| 4,4,4,4 | 3,104 | 41,155,569,744 |
| 4,4,4,4,4 | 6,711 | 1,268,105,019,240 |

For fixed common Alice arity the class count stabilizes at five settings, since there are at most five active rows and all unused rows are determined by $T$. The binary and three-ternary tests agree with the published counts cited in the README. This gives a finite classification for arbitrarily many Alice settings and arbitrarily large outcome sets, including unequal ones.

For a separate labelled-count check, let $K$ be a reduced key with rows of lengths $l_j$. Let $s(K)$ be its number of preserving grid permutations times the product of factorials of repeated row multiplicities. For each injection $i$ from its rows into Alice settings it contributes, after summing over injections,

$$ \frac{72}{s(K)}\sum_{i\ {\rm injective}}\prod_j
\left(\sum_{t=0}^{l_j}(-1)^t {l_j\choose t}(l_j-t)^{k_{i(j)}}\right). $$

Indeed the inner sum counts surjections. Each labelled lift recovers its active settings and distinct mask columns. Ordering the source and picking a grid permutation therefore counts it $s(K)$ times, since row entries in the source are distinct. Add $6\sum_i k_i$ for positivity. This surjection check follows the counting principle in Yang and Qian, §3.5. It agrees with the explicit key counts in all the displayed examples.
