# Internal review of PC-90606

[Proof](proof.md) · [Tests](check.py) · [Output](checks.txt)

## Exact scope

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4473) asks for all $r,d$ at all activities. The present result covers $d=2$ at all $r$, including a pressure deficit proportional to the fraction of sites outside canonical components for each fixed positive activity. There is no claimed gap uniform in the activity or the uniformity.

[Sarantis, Tetali and Zheng](https://arxiv.org/abs/2609.17468v1) already state the weighted degree-two conclusion for odd $r$ and for $r=4$. [Ferudun](https://eulersolve.org/papers/owr-17464-019/paper.pdf?v=8799bd763e2b) supplies the induced-cycle argument at unit activity and credits the earlier regional and doubling method. [Chang et al.](https://arxiv.org/abs/2611.15486) prove unit activity and its equality characterization for general degree. The activity extension here includes the remaining even uniformities starting at six. It is a short adaptation of the earlier regional method. The additional mechanism is a uniform deficit quantified by local singular values and disjoint contractions, including when no perfect matching exists.

The catalogue and intake search found the proposal and no solution submission indexed to this problem. It also found an unrelated result about reflected wave fronts. This comparison cannot exclude an independent weighted extension elsewhere.

## Attempts to invalidate a step

- **Activity inversion.** The covering sites are the empty ones. A cover of size $j$ contributes $\lambda^{n-j}$. Substituting $x=1+1/\lambda$ and multiplying $T$ by $\lambda^{2r}$ gives exactly the proposed partition function. At zero avoid the inversion. In (1) the extra factor is one on a union of maximizing components at every positive activity.
- **Bundles and duplicate edges.** Dual parallel edges are distinct sites. Multiplicity $r$ would violate simplicity of the original hypergraph and give a region without boundary. The proof always uses the strict cap. Internal edges must be summed before squaring the tensor. Two copies choose them independently. Boundary weights enter exactly once in the square.
- **A missed strict split.** The split may cut through a bundle, or may have boundary bits from a single endpoint on one side. A bit at the other endpoint still gives the indicated minor with a bit on the opposite side. The independent check $\det(M M^\ast)$ for this two-by-two submatrix is $w^2(y-1)^2>0$. Summing only part of a shared bundle and then taking a trace could spoil the norm estimate. The algorithm merges all indices joining the two current regions.
- **Exceptions.** On four vertices a non-extremal example is the simple complete graph for $r=3$, with deficit $2(x-1)^2$ relative to $T$. The closed odd cycle has a negative second eigenvalue. Replacing it by its absolute value would invalidate the comparison with the fourth moment. An odd region with a boundary doubles to a connected graph with a perfect matching, so the estimate used there is independent of the theorem being proved.
- **Sparse bridges.** A cubic graph consisting of a center joined to three odd triangles has no perfect matching, since each odd triangle forces its own bridge. We tested it and its doubled triangular region separately. The global argument counts the total vertices of odd regions before estimating the remaining pair adjacency graph. It needs no upper bound on the number of neighbors of a whole odd cycle.
- **Other degrees.** The edge-cover dual becomes a hypergraph for $d>2$. Even the fractional matching support need not decompose into pairs and cycles. We have no extension of the tensor argument that supplies the sharp comparison in those cases.

## Reproduction

The code uses integer comparisons at $\lambda=1/7,1/2,1,2,7$. It enumerates 8,632 labeled matrices over nine size and degree classes, calculates the cover polynomial by inclusion-exclusion and checks the original extremal expression and equality condition. In smaller cases and selected examples it enumerates individual edge subsets too. It separately checks the weighted pair norm and minor in 408 cases. The finite comparisons test the sharp bound and equality. The quantitative factor $q$ is proved analytically. No official checking program or external verification is claimed.
