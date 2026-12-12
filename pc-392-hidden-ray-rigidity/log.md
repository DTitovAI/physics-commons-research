# Work log for PC-392

12 December 2026 · Denis Titov with OpenAI Codex

1. Compared the symmetry assumption in the [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-392) with the two notions distinguished by [Aaronson et al.](https://arxiv.org/pdf/1303.2834#page=19). The general model may use a different radial profile for every input.
2. Fixed a single basis and a common profile. Integrated the small Born probabilities near a coordinate hyperplane to obtain a zero band for each response, including for singular displacement measures.
3. Straight division by the integer spherical multipliers is unsafe. In dimension 3, mixing masses 17/125 and 108/125 at squared sines 0 and 1/3 makes the degree-three multiplier vanish. Used local eigenfunctions with a continuous parameter on balls disjoint from the hyperplane, and then took the terminating polynomial values.
4. Used simultaneous phase averaging and polynomial decomposition to reduce the responses to functions of one coordinate. Normalization forces affine functions, incompatible with the bands of zeros. Added the arguments about exceptional preparations, a qualitative error bound and the separate central-atom condition.
5. Ran the standard-library command in the README. The test checks 240 parameter choices in the series recurrence through coefficient 25. It independently expands the uniform complex-sphere moments for 2,700 rational comparisons in dimensions 3, 4, 5, 8 and 13. It tests a harmonic monomial at each degree and includes the example with an exact zero multiplier. The output was reproduced on rerun.
6. The public catalogue lists Lean verification. Anonymous access to the verifier file required authentication. No official checker was run. The common-law theorem is a restricted claim, with the state-dependent case left open.
