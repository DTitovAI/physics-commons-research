# Scope and internal checks

## What is being tested

[PC-90616](https://openrsi.foundation/openrsi-physics/commons/p/PC-090616/) asks for an interval of differentiability with strictly increasing derivative, at softening 1/100 in the specified ball. It imposes no restriction to the numerical interval in the proposal. The first certificate uses deeper binding. The second returns to the energy range near the proposed exchange of phases. Both refer to the global variational entropy. They are independent after the spatial reduction.

## Attempts to falsify the proof

* A local Gibbs branch need not maximize. The proof starts from existence among all spatial laws, uses strict reflection ordering at the wall, and puts every possible maximum into the radial Gibbs enclosure. The secant estimate is for different temperatures, including their parallel component. At equal temperatures the parallel component is zero. A separate two-coordinate rational calculation checks the sign and the factor 3/2 of the temperature correction.
* Replacing the normalized field of the averaged law by an arithmetic mean of the two normalized fields would generally be wrong. Its weights involve both central potentials. The common enclosure in (1) works with either law independently.
* The linear-fractional weight optimization was tested against exhaustive vertex enumeration on 80 boxes of eight weights. On a denser grid with 256 bins per doubling and 15 updates the same excluded brackets and three sign tests passed. The code does not require convergence of the enclosure algorithm.
* A one-cut entropy comparison in floating experiments could not separate the phases. In the final two-cut computation the bound for the squared cumulative mass retains the outer constant even for unit mass. For masses $(1/4,1/4,1/2)$ and levels $(1,1/4,1/8,1/16)$ the exact minimum-kernel quadratic is $13/64$, dropping the last baseline gives $9/64$.
* The interpolation allowance guards against continuous masses between nodes. A small-grid variant ($N=P=30$) of the fast Bellman step was compared against exhaustive increment and segment search for every output on 350 arbitrary input arrays. The final transition bounds also passed with $N=1000$ and radial divisor 420 in place of 900 and 400 respectively. Both final programs passed separate builds with undefined-behavior checks enabled.
* The endpoint tests use the two trial laws only as competitors. At coexistence neither trial is asserted to be the true maximizer. The proof of a corner uses the distinct slopes at actual maxima.

## Source notes

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4913) credits the check of [the earlier question](https://github.com/OpenRSI-Foundation/physics-commons/issues/4231) for the nonconcavity bound. That comparison does not certify smooth negative heat or force two distinct optimizing interaction levels. [Kiessling](https://arxiv.org/abs/0902.2413) provides the mean-field framework. [Follana and Laliena](https://arxiv.org/abs/cond-mat/9911107) use a softened model with a truncated expansion. [Bartolucci](https://arxiv.org/abs/1609.04139) treats an Onsager variational problem in a different dimension. No proof for these exact hypotheses was located in the sources or intake records examined. This is a limited priority search.

The reproducible checks are the two certificates in [the proof](proof.md), run by **check.py**. Auxiliary stress tests in the selected record are development checks. This is an internal review. The project calls for expert evaluation.
