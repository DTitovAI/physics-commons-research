# Every finite joint-measurability pattern on one qubit

## 1. Statement

Let $V$ be a finite nonempty label set, $N=|V|$, and let $\mathcal F\subseteq 2^V$ contain all singletons and be closed under subsets. Write $F_0,\ldots,F_{m-1}$ for its inclusion-maximal members, called facets.

**Theorem.** There are POVMs on $\mathbb C^2$, one for each label, such that a subset is jointly measurable if and only if it belongs to $\mathcal F$. For $m\ge 2$ one can use exactly $q=2(m-1)$ outcomes for each label, with rational real positive definite effects, all of trace $2/q$. There is an explicit open neighborhood of this tuple, among normalized measurements with the same labels and outcomes, on which the pattern stays unchanged. For $m=1$ two outcomes suffice.

This gives an affirmative answer to [PC-9505](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9505) and to [Andrejic and Kunjwal, Conjecture 4, p. 31 of the arXiv version](https://arxiv.org/pdf/2003.00785#page=31) with general qubit POVMs. The number of outcomes may grow with the given pattern. A binary realization for every pattern and optimality of the outcome count are outside the claim.

## 2. Construction

If $m=1$, the only facet is $V$. Give every label the binary measurement $(I/2,I/2)$ with independent fair coins as a joint measurement. The stability argument in Section 5 applies with $q=2$ and $\delta=1$. Below take $m\ge2$ and $\alpha=1/(m-1)=2/q$.

For each facet index $j$ take the two real orthogonal vectors
$$
 u_{j,+}=(m,j)^\top,\qquad u_{j,-}=(-j,m)^\top.
$$
Let $P_{j,\pm}=u_{j,\pm}u_{j,\pm}^\top/(m^2+j^2)$. All $2m$ lines are different, including across signs. Each pair sums to $I$.

For each label $v$ form the index set $D_v=\{j:v\notin F_j\}$. It has at most $m-1$ elements because some facet contains $v$. Give $v$ the following $q$ outcomes, in any fixed order.

* For every $j\in D_v$ use a pair of effects $\alpha P_{j,+},\alpha P_{j,-}$.
* Fill the other $m-1-|D_v|$ pairs with two copies of $\alpha I/2$ each.

Each pair sums to $\alpha I$, so the effects sum to $I$. Denote this first measurement by $M^v$. For a subset $S$ put $U(S)=\bigcup_{v\in S}D_v$. Finiteness and downward closure imply
$$
 S\in\mathcal F\quad\Longleftrightarrow\quad
 S\subseteq F_j\text{ for some }j\quad\Longleftrightarrow\quad |U(S)|\le m-1. \tag{1}
$$
Thus every allowed set uses at most $m-1$ different pairs and every forbidden set uses all $m$.

## 3. Joint measurements on allowed sets

The empty set has the one-outcome parent $I$. For a nonempty allowed $S$, build an auxiliary POVM $H$ with the pairs $\alpha P_{j,\pm}$ for $j\in U(S)$ and $m-1-|U(S)|$ filler pairs as in Section 2. For each $v\in S$ its conditional output rule on $H$ is as follows.

On a pair in $D_v$ keep the outcome with its sign. Match the remaining pairs of $H$ bijectively to the filler pairs of $M^v$. On a matched pair ignore the sign and output a fresh fair sign. This works because the two input effects sum to $\alpha I$ and the desired outputs each have effect $\alpha I/2$. With conditional probabilities $p_v(i_v\mid b)$ for these rules given an outcome $b$ of $H$, set
$$
 G_{\mathbf i}=\sum_b H_b\prod_{v\in S}p_v(i_v\mid b).
$$
These are positive and normalized. Summing over all coordinates except any one $v$ recovers $M^v$. This is a joint measurement on the actual product of the given outcome spaces.

## 4. Incompatibility on forbidden sets and an explicit noise margin

Given a forbidden $S$, for each $j$ choose one witness $v_j\in S$ with $j\in D_{v_j}$. This chooses the two events $(j,\pm)$ in that label. The same label may witness several indices. In a prospective joint POVM, an atom belonging to two different selected events is dominated by both effects. If their labels coincide their outcomes are distinct. If the labels differ, the intersection of their rank-one supports is zero. Thus each nonzero atom is counted at most once. The sum of the selected effects would have to be at most $I$, whereas it equals $m\alpha I>I$.

For robustness use a linear inequality that holds for arbitrary jointly measurable effects in the same outcome positions. Index the $2m$ chosen events by $a=(j,\pm)$, write $E_a$ for the corresponding effect from the witness measurement, and set
$$
 K=16m^2-1,\qquad W_a=P_a-K(I-P_a).
$$
For any two distinct choices $a,b$, the absolute determinant of the original unnormalized vectors is at least $m$. It is $m|j-k|$ for equal signs and $m^2+jk$ for opposite signs. Their norm product is at most $2m^2$, so the absolute inner product $c$ of the unit representatives satisfies $1-c^2\ge1/(4m^2)$ and $1-c\ge1/(8m^2)$. The two eigenvalues of $P_a+P_b$ are $1\pm c$. Consequently
$$
 \lambda_{\max}(W_a+W_b)=2-(1+K)(1-c)\le0.
$$
Summing over all pairs in any subset of size $r\ge2$ bounds $(r-1)$ times the sum of its tests by zero. The empty sum is zero and each individual test is at most $I$. For any joint POVM, attach to each atom the sum of the tests for its selected events. Each such sum is bounded above by $I$. Multiplying by the positive atom under the trace and adding gives
$$
 \sum_a\operatorname{Tr}(W_a E_a)\le\operatorname{Tr} I=2. \tag{2}
$$
This also handles repeated witness labels, arbitrary parent ranks, and complex entries.

Now define the final measurements by
$$
 \delta=\frac{1}{16m^3},\qquad
 \widetilde M^v_i=(1-\delta)M^v_i+\delta I/q .
$$
All effects are positive definite with rational real entries and the same trace. On allowed sets mix the parent from Section 3 with the uniform product measurement in the same proportions. On forbidden sets the left side of (2) becomes
$$
 2m\alpha\left(1-\frac{\delta(1+K)}2\right)=2+\frac{1}{m-1}>2. \tag{3}
$$
This proves the claimed exact realization even after adding noise.

## 5. Stability under general perturbations

Let $\Delta^v_i$ be arbitrary Hermitian changes summing to zero within each measurement, with all operator norms below
$$
 \rho=\min\left\{\frac{\delta}{qN},\ \frac{1}{2m(m-1)(1+K)}\right\}.
$$
For an allowed set of size $s\ge1$, every noisy parent atom dominates $\delta I/q^s$. To the atom indexed by $\mathbf i$ add
$$
 q^{1-s}\sum_{v\in S}\Delta^v_{i_v}.
$$
This has norm below $\delta/q^s$. The zero-sum condition cancels the other labels' terms in each marginal, leaving exactly the required perturbation. For a forbidden set the score drops by less than $2m(1+K)\rho$ because $\|W_a\|_1=1+K$. The gap in (3) persists. For $m=1$ use only the first term of the radius with the values in Section 2.

This also permits all labels to have distinct measurements if desired. Independent small rational traceless diagonal changes with opposite signs in two outcomes avoid the finitely many coincidences, preserving the common trace.

## 6. Relation to earlier work

[Kunjwal, Heunen and Fritz](https://arxiv.org/abs/1311.5948) gave realizations with dimension allowed to vary. [Andrejic and Kunjwal](https://arxiv.org/abs/2003.00785) treated several qubit families and all patterns on four labels. See also [Kunjwal's survey](https://arxiv.org/abs/2512.10063) and [work on coplanar measurements](https://arxiv.org/abs/2609.38836). Here the Hilbert space stays two-dimensional. Each facet has its own pair of output directions, so the number of available outcomes carries the combinatorial information. The proof uses no joint-measurability criterion restricted to binary POVMs.
