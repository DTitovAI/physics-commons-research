# Research log, 5 December 2026 UTC

We compared the two-input obstruction, the recent three-ternary-setting result, Cabello's known five-by-nine strategy, Hesse contextuality and prior state-exclusion criteria. We derived the three-ensemble overlap estimate and its common local subbehavior independently, before consulting the task's constructive verifier. The qutrit dimension bound and general purity threshold follow from the reduced-state moments.

For a positive control, we reconstructed the published five-by-nine strategy by using the four indicated sign changes of a Fourier basis. This gives the orthogonal third ray for the third-coordinate pattern with the second coordinate negated, including the sign needed in Eq. (1d) of the printed construction. Official exact replay returned objective 45.

An exploratory finite sixth-root ray search suggested a four-by-twelve game with Alice's four mutually unbiased bases. We replaced the optimizer output by explicit Hesse line and point formulas and checked its algebraic POVMs and all classical assignments independently. The official checker verified objective 48.

To study arbitrary Bob POVMs at fixed Alice, we classified all ways a ray can be orthogonal to the twelve Alice vectors. A preliminary class list omitted the within-basis pair, which was detected by testing against the constructive game and added before deriving the bound. Semidefinite separation produced rationalized certificates. A new standard-library program re-enumerates the possible supports, proves all inequalities at every member of every symmetry orbit, and checks that each excluded set is covered. Search numerics are unnecessary for verification.

No global optimum for the question-pair product is claimed. The official checker evaluates constructions only. We compared our claims with the source literature and are submitting the new theorems for independent review.

## 7 December 2026 · Source correction for issue 252

[Renner et al., arXiv:2604.26605v1](https://arxiv.org/pdf/2604.26605v1), Theorem 2 and Appendix B, characterize full nonlocality through exclusion of the conditional states for every deterministic assignment on Alice’s side. Their Theorem 3 and Section V already show that four mutually unbiased bases (MUBs) suffice for a maximally entangled qutrit pair. We credit that framework and the four-input sufficiency result to them.

[Zambrini Cruzeiro and Cabello, Appendix C.3](https://arxiv.org/pdf/2611.36617#page=10) allow one of Alice’s three settings to have any finite number of outcomes when each of the other two has at most three. Their argument also covers the commuting-operator setting. Here every setting on both sides can have any finite number of outcomes, with local Hilbert spaces of dimension at most three. The quantitative claim is a local weight of at least $1/2592$ for every such qutrit correlation with at most three inputs on one side.

The original comparison omitted these points. The witness and numerical thresholds are unchanged. The registered checker returned L1 with objective 48 again. The fixed-basis verifier reproduced all 6,084 separators and the local-weight test reproduced all 972 exclusion checks.
