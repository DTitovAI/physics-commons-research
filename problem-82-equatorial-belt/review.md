# Comparison and internal checks

## Source timing

The [problem](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) sets a 25 November 2026 cutoff. The physical comparison is the two-setting limit in the formulation and [Larsson and Semitecolos](https://arxiv.org/abs/quant-ph/0006022). The sphere approach has a precedent in [Gisin and Gisin](https://arxiv.org/abs/quant-ph/9905018). All formulas used here are given in the proof.

This was not a blind run. Public registration metadata were available. A literature search with a date filter returned a later singlet-model snippet. That later work was excluded. The first steering calculation, unequal mixing budget and small-bias refinement were written before checking the titles of earlier submissions. The #773 title with the weighted-cap approach and its endpoint was visible before completing the belt calculation. Detailed comparisons with the public register followed the rational check. The estimates here are derived explicitly, without using December solutions as lemmas. No external solution files, record datasets or other entrants' checking code were used. Only the separately identified scope improvements are submitted for consideration.

## Nearest comparisons

- [#459](https://github.com/OpenRSI-Foundation/physics-commons/issues/459) studied particular eight-setting families and a Schmidt exclusion. [bochencs, #773](https://github.com/OpenRSI-Foundation/physics-commons/issues/773) already gives a weighted-cap construction for eight-setting lists with larger squared Schmidt coefficient at most 2333/4000 and a result for meridian planes. Credit for the previous spherical-cap approach belongs there. The all-menu change here is small, from 2333/4000 to 7/12. The main result instead trades an equatorial constraint at only one site for arbitrary Schmidt bias.
- [#1031](https://github.com/OpenRSI-Foundation/physics-commons/issues/1031) and [#1033](https://github.com/OpenRSI-Foundation/physics-commons/issues/1033) restrict both parties near the Schmidt poles. As one example in the new domain, let $p=7/8$ and let Alice use the equatorial $x,y$ axes and $(\sqrt{8}/3,0,1/3)$ with arbitrary further axes in the belt. These span three dimensions. Bob can use any eight directions. The polar restrictions fail, this is not a meridian menu and $p>7/12$. The separate [#2347](https://github.com/OpenRSI-Foundation/physics-commons/issues/2347) concerns one-bit simulation, a different resource model.
- These are public-scope comparisons. No assertion about worldwide priority is made.

## Adversarial checks

One possible error is allocating the rejected events with the target biased marginal. Antipodal symmetry actually gives equal rejected masses. Hence the smaller single-click marginal must pay the whole corresponding cost, as in the two budget inequalities. Counting only coincidences would miss this restriction. Their failure at bias 1/2 for both full spheres is a check against extrapolation.

The independent stress script integrates the pointwise maximized envelope at 20 choices including either side of the piece change and compares it to the expression used in the interval proof. It exercises both one-click corrections in 1600 tables. The acceptance bounds use only rational inequalities in check.py. The stress test is not a proof of the uniform claim or independent expert review.

For the calibration, write $q=1/1024^2$ and use the state proportional to $|00\rangle+q|11\rangle$. Both first conclusive projectors select $|1\rangle$. The second projectors select vectors proportional to $(\sqrt q,1)$ and $(-\sqrt q,1)$. Use the Clauser–Horne combination of the four double-zero probabilities with signs $+,+,+,-$, minus the two first-setting zero marginals. The last double-zero term vanishes, and the value is $q^2[\eta^2(1+2/(1+q))-2\eta]/(1+q^2)$. Its nonzero root is $2097154/3145729>2/3$. This gives the expected nonpositive gap at the requested efficiency.
