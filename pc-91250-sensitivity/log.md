# Development notes and internal review

28 December 2026 UTC. Times refer to recorded events.

- 18:40–18:46. Compared the proposal with #12098, #12185 and #12190. Examined the interval between the small-size certificates and the large-size bound. The main issue is the entire nonsymmetric chamber.
- 18:46. Tested an entrywise common-component bound with python3 -IB probe.py. For sharply uneven weights the empirical oscillation norm exceeded one third. The symmetric part in mass coordinates looked much smaller with python3 -IB weighted.py. No rigorous uniform estimate followed from these experiments. The exploratory scripts use floating arithmetic, with interior points only.
- 18:53. For comparable masses the adjacent-gap derivative admits a better estimate by using both endpoint equations and subtracting the mutual pole. Used the full height dependence of the reference term in the tail integral. The tilt by the equal-weight pole locations has a quadratic velocity field. It permits an analytic test of sharpness without relying on the numerical signs of Airy constants.
- 18:55. Wrote the proof. Ran python3 -IB check.py and python3 -IB crosscheck.py. The arithmetic majorant was 158.7067 below 161. The spectral and difference test at 3, 7, 16, 32 and 64 tips had error below 0.000002. Rechecked the chosen inequality against the motion at the edge.
- 18:59. Compared the public baseline again. Checked the whole approach for asymmetric competitors, arbitrary floor weights, and the normalization in the metric.

## Falsification checks

1. A local contraction alone would permit remote roots. Equation (4) starts with the earlier global estimate for every positive solution. The calculation first brings all such roots into the same cone.
2. The pair of maximal strain may straddle zero. The endpoint chosen by larger $F$ can be reflected, with the last-gap estimate taken on that new side.
3. Direct differentiation without the reference term loses control of the moving pole. The integral is split after differentiation. The derivative identity in §6 uses a second polynomial velocity on the reference branch, with zero real endpoint correction.
4. An edge correction in the lengths alone gives no Lipschitz lower bound. The centered tilt and the sign of the top gap supply a nonzero difference of derivatives.
5. The comparison factor is useful only where the derivative bounds and invariance hold. The argument provides no global exclusion for seven tips even though the tangent diagnostic includes that size.

The tests are internal and supplement the mathematical proof.
