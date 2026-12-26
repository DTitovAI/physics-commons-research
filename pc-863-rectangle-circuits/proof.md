# Rectangle circuits for binary measurements opposite two arbitrary alphabets

## 1. Result and scope

In [PC-863](https://openrsi.foundation/openrsi-physics/#commons/p/PC-863), take Alice's $m\ge1$ settings binary and give Bob two settings with $p,q\ge2$ answers. **Sections 2–5 give a complete generating rule for every such triple**. Its input objects are signed rectangles in dimension $h=(p-1)(q-1)$, nested cuts and a connectivity refinement. The classification has no enumeration over the $2^m$ Alice words. Only a separate verification of small cases uses those words.

For $(p,q)=(3,4)$ the counts up to relabelling, sorted by the number $r$ of active Alice settings, are

| $r$ | classes | labelled facets on exactly these $r$ settings |
|---:|---:|---:|
|1|2|14|
|2|2|168|
|3|7|4,992|
|4|36|900,864|
|5|108|40,135,680|
|6|128|646,410,240|
|7|59|3,452,682,240|

Use the first $\min(m,7)$ rows for the class count. Multiply each labelled entry by $\binom mr$ before summing. At seven settings this gives **342 classes and 8,852,111,786 labelled facets**. In particular the cutoff seven is attained. Of the 340 non-positivity classes, 308 are tight over every Bob word, 30 miss one word and two miss two words. Section 6 and [check.py](check.py) give the finite computation including representative generation.

The theorem covers an infinite subfamily of Werner's question. General local polytopes and the project's separate formal milestone for $(2,2,4,4)$ are outside this result.

## 2. A small matrix for the entire face

A deterministic word is $(x,i,j)$ with $x\in\{-1,1\}^m$ and $(i,j)$ in a $p$ by $q$ grid. Indices start at zero. Let $U$ be the additive tables $u_i-v_j$. A homogeneous affine functional (constant included) on the behaviour space has exactly the form
$$
 F(x,i,j)=g_{ij}+\sum_{\ell=1}^m x_\ell f^\ell_{ij},\qquad g,f^\ell\in U.
 \tag{1}
$$
Indeed indicator bases for the two Bob settings with one reference answer deleted at each, together with the constant, give $U$. Their products with $1,x_1,\ldots,x_m$ are observable and independent on deterministic words. Thus the homogeneous dimension is $(m+1)(p+q-1)$. Values on deterministic words identify the functional on the affine hull.

Define $Q$ by $(Qw)_{ij}=w_{ij}-w_{i0}-w_{0j}+w_{00}$ for $i,j>0$. It is onto and its kernel is $U$. Validity $F\ge0$ is exactly
$$
 z=g-\sum_\ell |f^\ell|\ge0
 \quad\text{entrywise},\qquad Qz+\sum_\ell Q|f^\ell|=0.
 \tag{2}
$$
Here and below $|f|$ is entrywise. Write $T=\{z=0\}$ and $M=T^c$. At a cell of $T$ the tight Alice signs are $-\mathrm{sign}(f^\ell_{ij})$ for nonzero entries, and both signs at a zero. There are no tight words over $M$.

For each $\ell$, put the $p$ row nodes and $q$ column nodes at potentials $u_i,v_j$ giving $f^\ell_{ij}=u_i-v_j$. These potentials are unique up to a common shift. Join row $i$ to column $j$ when $(i,j)\in T$ and $f^\ell_{ij}=0$. Include isolated nodes. Order the connected components by potential, breaking ties arbitrarily. For each consecutive gap take the set $S$ of all nodes above the gap in this order. Define
$$
 d_S(i,j)=1_S(i)-1_S(j'),\qquad c_S=Q|d_S|/2 ,
$$
where $j'$ denotes a column node. Construct a matrix $A$ with one column $c_S$ per gap in every such order and one $Qe_{ij}$ per missing cell, $e_{ij}$ being the unit table. Gaps between components at the same height **are included**.

**Nullity lemma.** For a nonzero valid score the face is a facet exactly when $\dim\ker A=1$.

Indeed a general score $\dot F$ vanishing on the tight words has $\dot f^\ell=0$ on the tie edges, by varying one free sign. Its potentials are arbitrary constants on the components modulo a global shift. Consecutive differences $t_S$ are free signed coordinates, so $\dot f^\ell=\sum_S t_S d_S$. At every cell of $T$ with nonzero $f^\ell$, the nonzero $d_S$ have its sign. At a tie in $T$ all those cuts vanish. Thus $\dot g$ must equal $\sum_{\ell,S} t_S |d_S|$ on $T$, with arbitrary residual $2w_{ij}$ on $M$. Additivity of $\dot g$ is exactly $A(t,w)=0$. This parametrization is bijective, including when $T$ is incomplete. The dimension of the vanishing space is the codimension of the tight face in the affine hull whenever it is nonempty. An empty tight set has the entire homogeneous space as annihilator and fails the test.

## 3. The explicit dictionary

For $S$ write $a,b$ for the two binary membership vectors and $\Delta a=(a_i-a_0)_{i>0}$, likewise for $b$. Then
$$
 c_S=-(\Delta a)\otimes(\Delta b)
 \tag{3}
$$
by $|a_i-b_j|=a_i+b_j-2a_i b_j$. A nonzero column is a signed indicator of a nonempty rectangle in the $(p-1)$ by $(q-1)$ grid. Every such signed indicator occurs, and determines $S$ up to complement. With the reference row outside $S$, take the indicated row subset and either the indicated column subset (negative sign) or its complement (positive sign), where the indicated subset omits the reference column. There are
$$
 L=(2^{p-1}-1)(2^{q-1}-1)
$$
unsigned lines. Missing cells have columns $Qe_{ij}=\Delta e_i\otimes\Delta e_j$, also signed rectangles. Retain the possible **cell labels** for each signed direction, including collisions when an arity is two.

For the actual score the kernel vector in the lemma has nonnegative entries, namely the potential gaps and $z_{ij}/2$ on $M$. On its positive support the columns have a unique relation up to scale, with all coefficients positive. Such a set is called a positive circuit. Indeed any independent second relation there would extend by zero and contradict nullity one. In particular its length is at most $h+1$. Equal signed columns cannot recur, and using opposite columns on the same line forces the length-two circuit.

A zero column on this support forces a singleton. A missing-cell column cannot be zero. A zero cut column has constant membership on one of the two node sets. The score is then proportional to the indicator of one Alice sign times a Bob subset or the whole Bob set. Only single-event positivity can be a facet, by decomposing larger sets into events. For a single event, the potentials have two levels, with a singleton node and a connected complementary tie graph, giving precisely one zero column and nullity one. More generally a score involving at most one active Alice setting decomposes into event indicators. For each sign separately the nonnegative additive table can be written as a sum of nonnegative one-variable tables by shifting the minimum of one term into the other. This also handles a score independent of Alice. We therefore add all single-event positivities explicitly and use at least two active settings in the rest.

## 4. Generating rule

1. Take each opposite pair on one line. For every subset of 3 through $h+1$ distinct unsigned lines take the matrix of their positive rectangles. Retain it precisely when it has nullity one with a relation having no zero coefficient. Orient the columns by the signs of that relation, also trying its overall negative. Weights are the absolute values of primitive integer coefficients. This gives exactly the possible nonzero positive circuits before assigning roles.
2. For each entry choose a matching missing-cell label or its cut from (3). Require distinct missing cells. Put $z_{ij}$ equal to twice the chosen weight on a missing cell and zero elsewhere.
3. Partition the cut entries into $2$ through $m$ nonempty groups. Within each group choose sides of the cuts so they form a strict inclusion chain. Use one binary measurement per group, with node potential the sum of its membership vectors multiplied by the circuit weights. Thus $f^\ell$ is the weighted sum of $d_S$ in the group. Put $g=z+\sum_\ell |f^\ell|$. All remaining Alice settings are inactive.
4. Keep the entry precisely when the zero-height extra columns obtained by splitting each level into its tie components as in Section 2 are independent modulo the span of the circuit. Equivalently, the rank after refinement must be the number of columns minus one.

Nested cuts never give opposite nonzero signs in one cell. Equation (2) therefore holds by the circuit relation and (1) is valid. The distinct levels of a chain recover exactly its cuts with their weights because each successive difference of subsets is nonempty. For a retained entry the nullity lemma proves facetness. Conversely every non-positivity facet supplies these data by separating its strictly positive component gaps from the zero ones. The latter are exactly the extra columns in step 4. This proves necessity and sufficiency without a genericity hypothesis. In particular, requiring every Bob word to admit a tight completion would invalidate the search.

## 5. Labels, lifts and duplicates

Adding an unused setting is allowed. For every non-positivity facet the bipartite graph of $T$ is connected on all nodes. Otherwise a nonzero additive table supported on $M$ is obtained from unequal constants on distinct components. Taking it alone for $\dot g$ would give a second annihilator independent of a score with active settings. Thus an unused setting adds no gap and changes no nullity. Conversely removing unused settings of a non-positivity facet preserves the nullity, as the true relation persists. In the search one may test just the active settings, then inject them into the requested positions.

For any specified scenario expand (1) on deterministic words, scale to primitive integer entries, and use the lexicographically least table under all permitted relabellings. Include permutations of Bob's outcomes, Bob input exchange when $p=q$, Alice setting permutations and independent sign flips. Include party interchange only for identical scenarios, here $m=p=q=2$. This is a complete orbit test by the uniqueness in Section 2. Inactive settings and repeated Bob response labels remain in the requested profile. No assumption about which inequalities arise by lifting is needed.

## 6. Finite census and reproduction

Run `python3 -I -B check.py --list` for the full non-positivity representatives of the two examples. Each line gives $z$ in row-major order and one vector of potentials per active setting, row nodes first. Use (1)–(2) and the injections of Section 5. Add $2m(p+q)$ single events, one class for $p=q$ and two otherwise in the examples. The script without `--list` prints summary checks.

The following optimizations are specific to the examples with $p,q\ge3$.

* For each size, `subsets_reps` extends all preceding support orbits by every new line and marks all relabelled copies. Removing one line proves the induction. The union size is checked against the binomial count. Permutations act on the mixed-difference quotient since they preserve additive tables. Use the support stabilizer for the overall sign. There are six signed circuit orbits for $(3,3)$ and 120 for $(3,4)$.
* A direction has at most one missing-cell label here. After choosing these labels, `groupings` puts the first remaining cut in every possible block and recurses. `chains` tries both sides of each cut up to simultaneous complementation, which flips the Alice sign. Two distinct compatible bipartitions have exactly one empty intersection among their four side intersections. This fixes their relative orientation for nesting. Thus fixing one side fixes every other one, and an unordered block determines its chain up to reversal and complementation.
* `extra` splits equal levels on the graph of available ties. Scaling or negating an extra column does not affect rank. The rank test uses integer elimination. The stabilizer of the signed circuit acts on the missing cells and blocks of unordered cuts. The stabilizer preserves primitive weights by uniqueness. Conversely the score recovers the circuit and its roles up to relabelling, so this quotient counts each class once.
* The number of images for Bob's labels, modulo Alice signs and ordering, equals the signed circuit orbit size times the number of grouping and cell images under its stabilizer. Distinct groups use disjoint signed directions. No two rows are equal up to sign, so restoring the Alice labels multiplies by $r!2^r$. As a separate check `double_check` redoes this count directly with potentials and cells. It checks distinct orbits and evaluates every deterministic word of each output. Tight rows reach homogeneous dimension minus one modulo 101. This certifies the rational lower bound by a nonzero minor, while (1) gives the upper bound.
* For $(3,3)$ one recovers 1, 3, 3, 2 non-positivity classes at two to five active inputs, hence ten classes including positivity, as in Zambrini Cruzeiro and Gisin, Table 2. The $(3,4)$ results are in Section 1 and [checks.txt](checks.txt).

## 7. Comparison

[Zambrini Cruzeiro and Gisin](https://arxiv.org/abs/2611.37893) give setting bounds and the two-ternary versus binary benchmark. [Yang and Qian](https://arxiv.org/abs/2612.25647), Sections 2–3 and 7, discuss positive dependencies, grouping, classification opposite three binary settings, and a threshold rule where one of two measurements is binary. See also the general finite-generation work by Y.-X. Zhang cited there as reference 17. The general circuit idea and the setting cutoff are prior context. The specialization here uses just rank-one signed rectangles, nested bipartitions and a connectivity refinement to classify all $p,q$ opposite binary settings, including the $(3,4)$ census.

[Earlier submission 7936](https://github.com/OpenRSI-Foundation/physics-commons/issues/7936) allows arbitrary Alice arities at fixed $(3,3)$. Here both Bob arities vary while Alice is binary. [Submission 520](https://github.com/OpenRSI-Foundation/physics-commons/issues/520) concerns four outcomes on both sides. Neither previous count is being claimed again.
