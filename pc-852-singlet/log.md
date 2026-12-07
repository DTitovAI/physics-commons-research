# Work log · 7 December 2026

[Problem PC-852](https://openrsi.foundation/openrsi-physics/#commons/p/PC-852) was proposed by eprnn in [issue 235](https://github.com/OpenRSI-Foundation/physics-commons/issues/235). We use the full independent-loss law and its unit emission assumption. The accepted problem proposal is distinct from this submission.

A search over symmetric Bell inequalities first fixed the perfect party’s directions. An exploratory seven-axis family gave about 0.64424. Three orthogonal axes on the lossy side then gave about 0.63738. Reversing the search and fixing the six icosahedral axes on the lossy side gave the three classes in section 2. Linear programming proposed coefficients. All reported proof bounds were recomputed from the exact Gram matrix, without optimization. The first decimal enclosure derived from rounded coordinates failed. The exact interval in section 4 replaces it. An equal-efficiency search did not improve the listed bound.

The matching model was found by retaining classes saturating the Bell bound. Four positive masses suffice. Enumerating all five-subsets and testing the resulting distinct facet directions proves coverage for every perfect-side direction. A separate test evaluated the complete nine-outcome tables at two efficiencies bracketing the endpoint. The technical record includes discovery commands, unsuccessful checks and solver logs.

A separate consequence for prepare-and-measure correlations uses signed rows and gives a threshold for this particular matrix. No claim of global optimality is made in that setting.

## Comparisons

- [Brunner, Gisin, Scarani and Simon](https://arxiv.org/abs/quant-ph/0702130) give the 2/3 comparison for one perfect detector and a maximally entangled pair.
- [Pál and Vértesi](https://arxiv.org/abs/0810.1615v4), section VI, report approximately 0.6520 for A44. We use different settings and do not optimize A44.
- [Pirinen](https://doi.org/10.5281/zenodo.24848061) gives an all-directions lower bound of 5000/9057. Our matching construction has restricted Alice axes.
- [Diviánszky et al.](https://doi.org/10.1038/s41598-023-39529-0) and [Zambrini Cruzeiro](https://arxiv.org/abs/2611.37926v1) concern the separate prepare-and-measure comparison in section 5.

The paper is submitted for assessment of correctness and novelty. No claim of a completed review or worldwide priority is made.
