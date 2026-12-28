# Internal adversarial checks for PC-626

**Revised scope.** Partial result on law-space amplification and temperature dependence for the normalized block sums already used by [Qingyun Qian in #3106](https://github.com/OpenRSI-Foundation/physics-commons/issues/3106). Stability in these spaces does not distinguish the critical model from the high-temperature iid Gaussian limit. No fixed law is identified as the scaling limit of the critical cubic model. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10660#issuecomment-8134903879).

The probe construction suggested by the reviewer is proved in §5, including the converse for replicated supports. It gives the same mechanism at the white Gaussian law. The test of temperature sensitivity is a separate result on one family.

## Scope of the original question

The [posted statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-000626/) allows the measure formulation. It requires a specified transformation and state space, applicability at and near criticality, treatment of possible loss of Gibbsianity, and a mathematical setting for fixed points and linear stability. It explicitly places proof of convergence to a three-dimensional non-Gaussian fixed point beyond its scope.

| Aspect | Coverage and limits |
|---|---|
| Infinite lattice, all integer scales, positive normalization on iterates | [Section 2](proof.md), including finite-energy nonstationary Ising inputs |
| Critical and nearby cubic laws | Sections 2 and 6, using no scaling hypothesis |
| Effective states after blocking | All finite marginals of an actual law, with reconstruction in Section 3 |
| One topology that sees local critical limits and one simultaneous derivative | Section 3, equations (3)–(6) on the local space |
| Fixed states, physical directions and stability | Sections 4–5 give gain estimates. All decaying fixed laws are unstable by this test, including the iid Gaussian. Critical stability remains unresolved. |
| Temperature sensitivity for the test model | Section 6, both sides of the transition |

## Attempts to break the argument

1. **Is the encoding secretly a trajectory?** Each coordinate is obtained from the distribution of a single finite probe and its absolute probe in the current law. It requires no future block laws. Conversely any finite characteristic function is recovered at a rescaled frequency. If the scale is zero, the tested random variable vanishes almost surely.
2. **What if a signed sum vanishes by cancellation?** Consider an alternating field with random origin. The average over two sites vanishes and the signed difference survives. This explains the maximum in (3) and the positivity requirement for blocking. Such a deterministic constraint is excluded by finite energy. A constant field with the opposite cancellation belongs to the compact set.
3. **Does the chart hide the difficulty in infinitely many separate norms?** A single pullback has norm at most one in the strong space because it selects among the same probes. In the local space the ratio of the two logarithmic weights is at most $1+\log L$, even when the support has holes. Direct composition replicates an individual coefficient by $1/(LM)^d$ on each site of the large cube. Differentiating the scalar quotient gives the remainder in (6). We claim analyticity in the stated law coordinates only. Smooth dependence of these coordinates on temperature is not assumed.
4. **An ambient eigenvalue might be inadmissible.** For an independent Gaussian addition the output second-moment ratio can be differentiated directly as $(A'+tB')/(A+tB)$, where $A,B$ are the two block mean squares and $A',B'$ the corresponding raw cross moments. Its derivative is $(B/A)(B'/B-A'/A)$. Halving for (4) gives (9) independently of (8). The explicit families giving (8) belong to the law domain. For the lower bound on the tangent norm ratio the fields may depend on the scale. The escape proof uses exact mixtures. Equation (10) supplies individual directions independent of the iterate at fixed laws.
5. **A small denominator could destroy uniform differentiation.** With long positive probes in a white field the denominator in (3) tends to zero. A common noise does not give the small-$B$ estimate of Section 4.1. The proof uses a decaying covariance and splits near and far displacements before sending the probe variance to zero. The bound on tangent size is independent of noise range. The derivative remainder need not be uniform over all ranges.
6. **Temperature and arbitrary added noise are different interventions.** The disordered phase tends to white Gaussian along the temperature family although that fixed law has large differential radius in the wider space. The off-critical estimates are uniform on compact intervals strictly in one phase. The independent subcube approximation first fixes the subcube size. The critical separation test follows by adding logarithms of actual variances with no Gaussian approximation at criticality. The fractions in (12) refer to the scale index. No single simultaneous set of good scales for both sides is asserted.
7. **Does this duplicate #3106?** The block rule, compact domain, instability under constant admixture and the telescoping variance identity are prior work. The gain lower bound inside the decaying class uses realizable perturbations. The ambient spectral radius follows from the encoding by the argument attributed in §5. The application along the physical temperature curve is distinct from a general Banach-space stability theorem. See [Section 7](proof.md).

## Reproduction and boundary

[check.py](check.py) enumerates small exact laws and the overlap of finite moving averages. [crosscheck.py](crosscheck.py) computes complex transforms after direct and nested averaging and tests a one-sided derivative by finite differences. The missing-divisor control must be detected. [Outputs](checks.txt) cover these finite diagnostics. No finite computation verifies the infinite-volume limits.

These checks are internal. There is no claim of independent confirmation. Universal exponents, a full classification of limiting laws and an interaction-space construction remain outside the submission.
