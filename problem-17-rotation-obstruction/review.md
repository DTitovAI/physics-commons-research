# Internal review and limits

## Coverage

The graph can be irregular. The rotational hypothesis applies only to a phase measure, and an approximate one suffices for the second assertion. The obstruction holds for arbitrary numbers of orbits and any $n$, hence throughout the task range. For $m=3,6,9$ use row three. For $m=5,10$ use the order-five triple argument. Order seven has its own triple argument and order eight its own pair row. At $m\ge11$ the first ten moments vanish. The proof does not extend the bound to all measures or to an unrestricted dense graph, and gives no optimal score.

The benchmark's lower reference $2760/3987$ is above 0.69. The 512-vertex calibration is below the reference and is included to show the scope and to test the conventions. No gain on a construction record is claimed. The upper bound is the result submitted for mathematical review.

## Counterchecks

* Applying rotation averaging directly to an adjacency-dependent integrand would assume extra graph symmetry. The proof eliminates adjacency by a positive part first. The degree price at the first endpoint depends on that endpoint and a third independent vertex, so it does not depend on the second endpoint when invoking the minimum degree. Independent sampling is with replacement, including the diagonal loop.
* Summing the sine and cosine quadratic forms uses $1-\cos t$. The sign of the resulting trigonometric term is checked on phases zero, a quarter turn and a half turn. At the last angle it is $-2$. The transported test loses at most four times the mean angular displacement. Prices are functions of the reference angles, so no slope term is needed.
* Bernstein positivity is checked on the entire interval. The triple grid is extended to all phases by a bound on the second derivative before taking positive parts. Differentiability at the positive-part kink is unnecessary. Using a single constant price of 0.6 breaks the three-angle certificate in both orders. This failure is checked in stress.py.
* A separate test evaluates the original unfolded angles and every rotated copy on 20,000 triples per order. The test also reads the graph from disk, counts both opposite neighbor classes at every vertex, and verifies the exceptional degrees. These floating tests are diagnostics. The rigorous bounds come from the exact verifier.
* The angular measure of the calibration has order 16, despite the deletion of a single within-phase edge. An order-four invariant measure alone would not meet the theorem's hypothesis.

## Comparison constraints

The task and [the October 15 version of O'Keeffe](https://arxiv.org/abs/2610.21271v1) describe the split-cluster lower-bound setting. Only its first-version abstract was consulted as a construction reference. No supplementary data or author code was used. The works listed under Problem 17 include earlier graph constructions, a comparison for twists, a two-square-orbit limit and a result for at most four limiting phases. The present restriction allows any number of phase values, with an explicit hypothesis on the phase measure. None of these scope comparisons claims a general improvement over an unrestricted threshold. No independent expert review or priority is claimed.

[Yohtaro Soga's #146](https://github.com/OpenRSI-Foundation/physics-commons/issues/146) already gives arc discrepancy greater than $0.04565723$ at $\mu\ge2760/3987$. For an $m$-invariant phase measure, decompose any half-open arc into whole periods and a remainder of length below one period. Each whole period has mass $1/m$ and the remainder has mass between zero and $1/m$. Thus discrepancy is at most $1/m$, excluding exact invariance for $m\ge22$ at that threshold. Here the finite bound $d<0.6895$ also covers $m=3$ and $5\le m\le21$, and the $0.69$ bound tolerates mean transport error $1/8000$ for every stated order. This is a scope comparison from the accepted summary. No later proof or graph data enter the certificates.
