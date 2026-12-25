# Scope and internal cross-check

The main proof treats the joint periodic limit, including odd periods, rather than multiplicity of every possible infinite-volume local minimum. Its locality estimate is averaged under the specified random costs. It says nothing about a boundary rule that inspects the internal costs to choose which edges to cut.

## Second route to qualitative uniqueness

Here is a separate check on the role of the exposed edge. It does not use the finite window count.

Take any two subsequential joint laws, allowing them to be the same. Such limits exist by tightness of fixed coordinate marginals and the countable product criterion (choose compact coordinate sets with summable error probabilities). Each law has i.i.d. cost marginal and is translation invariant. Finite local improvements are excluded by passage to the limit since each strict improvement with prescribed local occupancies is open and it can be made on sufficiently large tori. Sample the two matchings conditionally independently given the common environment. Their joint law is invariant by uniqueness of disintegrations.

There are no finite components of the dimer difference by exchange and absence of finite ties. There are no rays either. Each vertex of a ray could send one unit to its endpoint, contradicting equality of expected mass sent and received per vertex if an endpoint had positive probability. The equality follows by summing translation invariance over displacements and using nonnegativity. Countability now excludes any endpoint.

On a double ray start at an arbitrary vertex and follow the first matching, then the second, repeatedly. Use the indexing of the proof in both directions, $i\in\mathbb Z$, with $v_0$ the start. The two finite exchanges in (2) still hold, so $\sup_k H_k$ is a finite real number. Moving the start to $v_j$ translates the indices and subtracts $S_j$ from all scores. In particular for each positive integer $m$ the set of indices with scores within $1/m$ of the supremum shifts covariantly along this orbit. It has no leftmost or rightmost index almost surely. Otherwise every vertex in this two-step orbit could send one unit to that distinguished vertex, again impossible. The two parity orbits are handled separately by starting at each vertex with the first matching. It follows that
$$
   \sup_{k<0} H_k=\sup_{k\ge0} H_k.
$$
No attainment of the supremum is required.

Fix a candidate first edge $e$ from the origin. For each subsequence retain also the two torus configurations minimizing with $e$ forced in and out. These form a list independent of $J(e)$. In a further weak limit the list together with all *other* lattice costs is independent of $J(e)$: this holds on every fixed finite set of other coordinates eventually, as periodic copies leave the set. List membership of the actual matching passes by closedness. Conditionally on all costs, sample the two lifted laws independently. This induces the original joint law on the actual matchings. The two lists jointly, along with outside costs, are independent of $J(e)$, since each conditional list law depends only on outside costs.

For each of the at most four candidate pairs forming a double ray through the origin with first edge $e$, the negative-index supremum does not involve $J(e)$ and the nonnegative one equals $J(e)$ plus a quantity independent of that cost. Candidates with infinite suprema cannot realize the required finite equality. Each remaining candidate specifies a singleton value for $J(e)$. Nonatomicity eliminates all four. A union over first edges and then vertices proves equality of the two actual matchings almost surely. Conditional independence of two copies of the same law gives a point mass conditional on the costs, and comparing different subsequences shows the point masses agree. This recovers the joint conclusion without estimating convergence rates.

## Finite stress tests

The script compares the actual change in cost of short segments against (2) in both directions. It tests incomplete windows and repeated maxima. It compares optima before and after deterministic cuts on 320 small tori including odd tori, with integer perturbations that separate subset sums. It also forces a long alternating segment on which all 96 middle tests are far. This last example explains why the probability bound on near tests alone cannot suffice. These are deterministic checks on inequalities and conventions, not statistical evidence of a limit.
