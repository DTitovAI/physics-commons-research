# A leaf-cover test for chromatic roots on subdivided multigraphs

Let $H$ be a finite loopless multigraph of maximum degree at most $D\ge3$. Replace each edge by its own path of length at least $h$, with disjoint new interiors. Then the resulting graph has no chromatic zeros for $|q-1|\ge D-1$ under the following sufficient conditions.

| $D$ | $h$ here | $h$ sufficient in [4761](https://github.com/OpenRSI-Foundation/physics-commons/issues/4761) |
|---|---|---|
|3|4|5|
|4|3|4|
|5 to 9|3|3|
|10 to 23|2|3|
|24 or more|2|2|

Take $D$ equal to the actual maximum degree for the corresponding half-plane statement in [PC-8138](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8138). Parallel core edges and unequal path lengths are allowed. This is a partial result.

## Centering and a spanning-tree discount

Write $R=D-1$, $r=|q-1|\ge R$, $t=R^{-h}$. For integral $q\ge 3$, the number of extensions on a length-$l$ path with fixed endpoint colors is
$$(q-1)^l q^{-1}[1+(-1/(q-1))^l(q{\bf1}_{=} -1)],$$
by the two eigenspaces of the off-diagonal all-ones matrix. Divide the chromatic polynomial by $q^{|V(H)|}\prod_e [(q-1)^{l_e}/q]$. Averaging over the independent endpoint colors and expanding gives a partition function of mutually vertex-disjoint connected edge sets $A$ with activities
$$w(A)=F_A(q)\prod_{e\in A}(-1/(q-1))^{l_e},\qquad F_A(q)=\sum_{J\subseteq A}(-1)^{|A|-|J|}q^{|J|-v+k(J)}.$$
Here $v$ is the number of incident vertices of $A$ and $k(J)$ counts components on all $v$ vertices. The identity continues rationally. A bridge forces $F_A=0$ by pairing subsets. A loop contributes $q-1$. For an ordinary nonbridge edge, splitting the subsets gives contraction minus deletion.

For connected loopless bridgeless $A$, put $c=|A|-v+1$ and let $\tau$ count spanning trees with edges distinguished. Then
$$ |F_A|\le r^c[1+(\tau-1)/r]\le \tfrac12(1+1/R)\tau r^c.$$
Indeed, remove loops as factors and recurse on a deterministically chosen nonloop edge, terminating at bridges with zero. There are at most $\tau$ surviving branches by spanning-tree deletion and contraction. Each deletion lowers cycle rank by one. Only the branch contracting every selected nonloop can collect $c$ loop factors. Also $\tau\ge2$. This argument includes the two-vertex parallel case.

## Why the leaves matter

Fix a vertex as root. Charge the last bound equally over spanning trees $T$ of $A$. For $v$ vertices each tree edge costs at most $t$, while each extra edge costs at most $Rt$ since $r^{1-h}\le R^{1-h}$. At most $(D-2)v/2+1$ nontree edges are available among these vertices. Each leaf of $T$ must meet at least one chosen extra edge or else its tree edge is a bridge.

Put $a=1+Rt$, $b=a^{(D-2)/2}$ and $s=4/5$. The sum over admissible extra edges costs at most $a b^v s^{\ell(T)}$, where $\ell$ counts all degree-one vertices including a degree-one root. To see this, sample each possible extra edge independently with probability $Rt/a$. Multiplying this probability measure by $a$ per available edge gives exactly the weights. Each leaf coverage event has probability at most $1-a^{-R}\le 1-e^{-1}<s^2$. The probability of their intersection is at most the product of their square roots. Indeed each variable appears in at most two indicators. Integrate variables one at a time by Cauchy–Schwarz, replacing both participating functions by their conditional root-mean-squares (use the constant one if needed). Repeating leaves the product of the individual $L^2$ norms.

## Nonvanishing

Write $Y=3/(10R)$ and set
$$ d=\tfrac{1+1/R}{2}ab[(1+Y)^D-1-D(1-s)Y],\qquad
 e=\frac{tb}{Y}[(1+Y)^R-1+s].$$
We show $d+e<1$. For $2\le R\le9$ see the exact rational test below, squaring after factoring out $b$. For $R\ge10$, $b\le e^{1/2}<1.65$ and $ab\le\exp(0.55)<1.734$ (the exponential in this sentence is Euler's). Hence
$$ d\le0.55\cdot1.734(1.391-1-0.06),\qquad
 e\le(1.65/3)(1.35-0.2),$$
using $\exp(0.33)<1.391$ and $\exp(0.3)<1.35$. The sum is below one. All displayed exponential comparisons can be checked by Taylor through degree 10 with a geometric tail.

For the partition function on any induced subgraph, the ratio to its value with any one root deleted lies within $d$ of one. Induct on the vertex count, starting at the empty graph with value one. Each polymer at the root contributes its activity times a quotient bounded by $(1-d)^{-(v-1)}$ by successive vertex deletions in the smaller graph. Sum using the tree bound above. Rooted trees embed injectively into the tree of non-backtracking edge paths from the root. Allowing repeated vertex labels only increases the bound. A planted subtree, including its incoming edge, costs at most $Y$ by truncation in depth: the recursion at $Y$ is $tb[(1+Y)^R-1+s]/(1-d)\le Y$. The empty child set receives weight $s$. At the root at least one child is required and a sole child incurs the leaf factor. The resulting bound is exactly $d$. This closes the induction and the removed scalar factors are nonzero.

The estimate loses cancellations between overlapping cycles and gives no general conclusion for paths of length one.
