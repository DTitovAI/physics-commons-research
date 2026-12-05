# Research log, 5 December 2026 UTC

The earlier accepted submission covered one-layer trusted noisy repetition. This follow-up uses a fresh random bias for each inner block, a public forward mask and an outer binary test. The public starting points were the project statement, our previous accepted claim and the primary sources in the proof.

- Calculated finite differences of Bob and Eve affinities for concatenated noisy repetition before moving to a continuously randomized inner block. Derived both a local Gaussian limit and a finite reverse channel bound. The first supplies the analytic curve. The second turns strict inequalities into elementary finite arithmetic certificates.
- Replayed the cases and comparison commands in the README. At 13.35% a 6,400-qubit inner calculation with 90 retained Fock levels had an inconclusive lower bound. Taking 120 levels gave a strictly positive affinity margin above 0.00002314 and sufficient outer length 1,048,576. All retained eigenvector approximations are checked by rigorous residual bounds.
- The dyadic construction at 13.397459% used inner length 2^320, outer length 2^53 and 499-bit precision for the latent probabilities. The lower-bound and upper-bound proof of different channel entropies is mathematical. It does not estimate a laboratory key rate.
- Compared covariant correlated encoders, one-way noisy preprocessing and existing literature for the same binary channel. Documented the overlaps in the proof. Additional search on doubled local channels did not yield a certified improvement. Direct Gaussian-pair matrix checks tested sharpness within the stated test class. No claim of an optimal general one-way threshold is made.
- Ran the original checker against the small representation it supports. For example q=0.13012 with noise 0.399 gave a strictly negative rate in this family; the test at the same q with noise 0.395 enclosed zero. The submitted checker protocol gives q=0.13011, noise=0.395, m=2000. Exact outputs, program fingerprints and all five direct finite examples are in verification.json.

[Previous project decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/228#issuecomment-7428904952) · [Primary source comparison](proof.md#prior-work-and-scope) · [Replay instructions](README.md#reproduction)

## Finite noisy-parity comparison, 5 December 2026

Derived the second-order Walsh decomposition for every real mean-zero perturbation of a uniform word. Proved its product bound by conditional hyperbolic averaging, and used the two-by-two parity blocks of Bennett, Mor and Smolin for a sharp all-amplitude comparison. Direct matrix calculations compared 24 quadratic perturbations and 64 finite parity pairs. Interval arithmetic separately checked 36 parameter/weight cases up to weight 128. [Proof](parity-obstruction.md) · [Numerical comparisons](parity-verification.json)

## Multimode comparison and finite compression, 5 December 2026

Proved the weighted determinant contraction by comparing partial sums of matrix leverage scores on upper spectral sets. Applied the result to the positive-square-root Wigner overlap for correlated Gaussian hypotheses. Exact rational matrices, random complex matrices, and direct two-mode density matrices check the formulas independently. A 16,384-qubit finite calculation originally gave an inconclusive result because of its square-root leakage penalty. Bounded likelihood under parity reflection improves the penalty to first order in the discarded probability. The same computed sectors then certify a positive finite margin at 13.365%. Both the first verdict and its interval recalculation are preserved. [Determinant proof](multimode-gaussian.md) · [Finite proof](likelihood-tail.md) · [Recalculated verdict](tail-verification.json)
