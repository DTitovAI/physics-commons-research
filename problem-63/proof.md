# Strict negative edge correlations for bipartite forests with column-dependent activities

Denis Titov, independent researcher. December 9, 2026. Mathematical follow-up to [OpenPhysics-Bench Problem 63](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation).

Let $K_{m,n}$ have $m$ labelled left vertices and $n$ right vertices (columns). An unrooted spanning forest is any acyclic subset of its edges, with isolated vertices allowed and counted once. Assign every ordinary edge in column $j$ weight $t_j>0$; the weight of a forest is the product of its edge weights. Fix distinct edges $e,f$. Their individual weights $w_e,w_f>0$ may be arbitrary, even if they differ from the ordinary column weight.

**Theorem.** For $2\le m\le6$ and every $n\ge2$, the occupation indicators of $e,f$ have strictly negative covariance. This includes arbitrarily many independent column activities. The theorem gives the following explicit lower bounds on the Rayleigh difference.

Write $Z_i$, $i=0,1,2,3$, for the total weights of forests containing respectively neither marked edge, only $e$, only $f$, or both, omitting both marked weights from every product. Write $\Delta=Z_1 Z_2-Z_0 Z_3$, let $J$ be the set of marked columns, and put $B_j=1+mt_j$. Then

* When both marks lie in a single column $c$,
  $$
  \Delta\ \geq\sum_{j\ne c}t_j^2\prod_{\ell\notin\{c,j\}}B_\ell^2 .
  $$
* When the marks lie in different columns $c,d$,
  $$
  \Delta\ \geq\ h\,t_ct_d\prod_{\ell\notin\{c,d\}}B_\ell^2,\qquad
  h=\begin{cases}m-1&\text{if the left endpoint is shared},\\1&\text{otherwise}.\end{cases}
  $$

Indeed, for the complete partition function $Z=Z_0+w_eZ_1+w_fZ_2+w_ew_fZ_3$, elementary subtraction gives $\operatorname{Cov}(\mathbf1_e,\mathbf1_f)=-w_ew_f\Delta/Z^2$. All displayed bounds are positive for the stated sizes.

## Finite certificate for every number of columns

Represent the partial forest by the partition $\pi$ of the left vertices according to their connected components. Initially these are $m$ singleton blocks. A new column with neighbour set $S\subseteq[m]$ creates a cycle precisely when two members of $S$ belong to the same block: their pre-existing unique forest path closes a cycle through the new column. Otherwise the step is legal and the intersected blocks are merged. Denote the new partition by $\pi[S]$. Distinct attachment choices are counted separately even when they lead to the same partition. Forgotten isolated columns and completed components have weight one. This recurrence counts labelled forests with their specified activities without rooting them.

To compute the two products in $\Delta$, grow an ordered pair of forests. For any unmarked column $j$, call it active when either neighbour set has size at least two. If both copies select zero or one edge, neither partition changes and the total weight is $B_j^2$. Every active column decreases the sum of the two numbers of partition blocks by at least one. The sum starts at $2m$ and stays at least two. Therefore at most $2m-2$ unmarked columns are active regardless of $n$. Process the marked columns last.

For a chosen set $U$ of $k$ labelled active unmarked columns, take their order to be any fixed order. To compute the coefficient of $t_j^{d_j}$ at this column, transfer each partition pair $(\pi,\pi')$ to $(\pi[S],\pi'[S'])$ once for each legal ordered pair $S,S'$ with
$$
|S|+|S'|=d_j,\qquad \max(|S|,|S'|)\ge2 .
$$
All other unmarked columns contribute $\prod_{\ell\notin U\cup J}B_\ell^2$. For each marked column, enumerate all legal choices in each forest, record which marks were used, and multiply by its activity raised to the number of selected **ordinary** edges. Attach these marked columns separately to the two final partitions. Keep the counts for mark patterns $(1,2)$ with plus sign, and for $(0,3)$ with minus sign.

This gives integers $C(\mathbf d,\boldsymbol\alpha)$ for the activity exponents on active and marked columns. Renaming the active vertices permutes the exponents without changing the coefficient: the underlying labelled forest pairs and the marked edges are carried bijectively to themselves after relabelling. It suffices to enumerate nondecreasing sequences of $k\le2m-2$ exponents from 2 to $2m$. Reconstructing the polynomial uses each assignment of these exponents to its labelled columns exactly once. In full,
$$
\Delta=\sum_{U\subseteq[n]\setminus J,\ |U|\le2m-2}
 \bigg(\prod_{\ell\notin U\cup J}B_\ell^2\bigg)
 \sum_{\mathbf d\in\{2,\ldots,2m\}^{U},\,\boldsymbol\alpha}
 C(\mathrm{sort}(\mathbf d),\boldsymbol\alpha)
 \prod_{j\in U}t_j^{d_j}\prod_{j\in J}t_j^{\alpha_j}.
$$
The inner polynomial is finite since marked columns have only $m$ incident edges each. The resulting identity also holds when $U$ is empty. Partition and integer transfers in the accompanying certificate implement exactly this formula.

## Integer results

The table counts nonzero coefficients indexed by sorted active exponents and ordered marked exponents. All are positive. All other entries are zero, by exhaustion of the finite recurrence.

| $m$ | Same column | Shared left endpoint | Disjoint |
|---:|---:|---:|---:|
| 2 | 6 | 4 | 4 |
| 3 | 44 | 45 | 45 |
| 4 | 162 | 220 | 220 |
| 5 | 467 | 776 | 776 |
| 6 | 1172 | 2271 | 2271 |

For the single marked column the entry $\mathbf d=(2),\boldsymbol\alpha=(0)$ equals 1. For two marked columns the entry $\mathbf d=(),\boldsymbol\alpha=(1,1)$ equals $m-1$ for a shared left endpoint and 1 for disjoint edges. Keeping these entries in the positive expansion proves the asserted bounds. All three cases exhaust possibilities by relabelling left vertices and jointly relabelling right vertices and their activities.

For a numerical illustration in exact arithmetic, take $K_{4,4}$ with column weights $1,2,3,5$ and disjoint marks in the first two columns. Independent edge-by-edge inclusion and exclusion gives
$$
(Z_0,Z_1,Z_2,Z_3)=(2295020,823372,622556,216712),\qquad
\Delta=15236804592,\qquad
\operatorname{Cov}=-35270381/26632544256.
$$
The separate reconstruction program checks all three mark patterns against individual-edge counts in 36 cases, including rational and unequal weights. The finite certificate is the proof for unbounded $n$. In a separate search with weights varied edge by edge and with some edges absent, 160 graph/mark choices gave 158 negative and two zero covariances.

## Prior results and scope

The general request is a positive covariance in an ordinary forest. The computation instead excludes a class of possible counterexamples. For large $n$ the class has unbounded cycle rank $(m-1)(n-1)$ and unbounded edge count. For generic independent activities $t_j$, it is outside the common-fugacity setting. Arbitrary independent weights on **all** edges and arbitrary left size beyond six are open here.

Cao and Fu prove strict correlation inequalities for uniform forests on complete bipartite graphs of all sizes. Schubr's preprint gives a common positive fugacity on complete bipartite graphs and an incident-edge inequality for arbitrary graphs and positive activities. Its comparison is especially relevant to the disjoint-edge case above. The present transfer includes disjoint pairs with independently weighted columns and gives explicit positive lower bounds. [Cao and Fu](https://arxiv.org/abs/2610.36749) · [Schubr](https://research.luminaryoddities.org/degree-laws-and-edge-correlations-for-random-forests/v/3)

The benchmark page describes certificates for arbitrary activities on $K_7$, all graphs of cycle rank at most six and all graphs with at most 15 edges. Yohtaro Soga's submission proves sharp bounds for weighted wheels. Denis Titov's earlier comment there concerns a positive-cluster-weight extension on wheels. The graph family, measure in that comment, and certificate differ from the present bipartite result. This submission is a post-freeze mathematical follow-up and makes no claim to a cutoff-eligible counterexample or leaderboard score. [Benchmark](https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation) · [Soga, issue 150](https://github.com/OpenRSI-Foundation/physics-commons/issues/150) · [Titov, earlier comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/150#issuecomment-7430303651)
