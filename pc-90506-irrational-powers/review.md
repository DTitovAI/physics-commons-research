# Scope and attempts to falsify the argument

## Comparison

[UP24, Conjecture 4.1](https://arxiv.org/abs/2504.04845) asks about all non-even powers above two. [Bilyk, Glazyrin, Matzke, Park and Vlasiuk](https://arxiv.org/abs/1908.00885) give design regimes. [Park, September](https://arxiv.org/abs/2609.32973) treats great circles and irrational finite-rank restrictions, among other results. [Park, October, Sections 6–7](https://arxiv.org/abs/2610.40475) gives the denominator criterion, a local obstruction to extending it and an explicit account of what remains open for irrational exponents.

The [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3730) asks for every minimizing measure. A finitely supported replacement would be insufficient. The proof gives pointwise finiteness for all irrational exponents before the uniformity argument. The local analytic continuation starts from any accumulating subset, including zero-dimensional compacta. It does not assume a finite-rank feature map. I did not locate this general irrational conclusion in the papers and public entries checked. This is a proposed partial answer to the combined question.

## Internal review

1. **Thin sets.** A mere real-analytic defining equation could contain an interval in a larger real variety and would not give complex continuation. The contraction identity defines a holomorphic zero set. Every pair on that set satisfies exactly the polarized Gram identity. The sign of the original dot product is fixed only in the first real chart.
2. **Extension to a larger component.** An arbitrary curve inside a surface is insufficient to propagate the functional. Maximization of the germ dimension after fixing minimal ambient dimension is essential. Relative openness on the regular locus follows from dimension equality. Local reducibility at a singular point does not imply global reducibility.
3. **Change of chart.** The nonvanishing holomorphic transition factor needs only a local logarithm on the overlap. A path-dependent phase of a marked functional does not affect its modulus. A second continuation never requires two remote branches to have any common phase. Positivity between limit points follows from matrices within one component for each fixed index of the outer sequence.
4. **Approaching the hyperplane.** A sequence of individual centers could converge to just one point. Applying the minimum principle at countably many distinct radii in each chart gives an infinite limiting positive set in the hyperplane. Each trace on a radius is taken before passing to the limit.
5. **A real obstruction.** A rational power $5/2$ allows a double zero paired with a fifth-order zero. On the degree-two tensor curve one obtains a degree-five PSD kernel. This verifies that the argument would be wrong if irrationality were dropped. The rational example alone says nothing about global minimization.
6. **Uniformity.** A sequence of finite restrictions collapsing on a point need not have an infinite Hausdorff limit. Section 5 uses local multiplicity under holomorphic perturbation. The conclusion of Section 4 on individual minimizers does not require Section 5.

The test script checks finite power-series and chart calculations, a negative quadratic form on an unrestricted chart at irrational exponent, and the exact rational control. It cannot check the analytic extension lemma. That lemma and the limiting descent are the main requests for expert review.
