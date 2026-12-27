# Work log · PC-12621

26 December 2026, UTC. The accompanying trace.jsonl selects technical events during the work.

1. Read the source paper and its sampling description, checked related work on angular records and compared PC-12620. Distinguished uniform bit strings, stratification by count, and individual suffixes. Fixed the quantum dynamics for every comparison.
2. Expanded the normalized projector kernel on the Boolean cube. Normalizations preclude replacing it by an unnormalized amplitude. The weighted denominator has to be transformed separately. Used tensor powers and binomial smoothing to get a distribution instead of only its mean.
3. Tried a history on rotations and searched small matrix instances for opposite trends. Added an exact count calculation. At cosine 1/16 the limiting cosine at distance four is 781/4096 under count sampling. For the random matrix at length 15 the two means of squared magnitude were 0.76132 and 0.73227 for fair bits, 0.35874 and 0.58308 for uniform counts.
4. Used returns to the smaller sector to handle rectangular blocks. Checked the stationary-measure input. The random number of returns and a possible incoming vector close to a singular hyperplane required a hit-probability and reversed-product argument. Added a uniform martingale estimate to pass to the count mixture at central distance.
5. Ran python3 -I -B check.py and reran after adding direct mask enumeration. The length-9 population calculation included both second and fourth powers of the magnitude. The length-15 comparison used all masks of sizes 1 and 4. The longer experiment used 4096 pairs per cell and one fixed Hamiltonian. See [checks.txt](checks.txt) for the 24 estimates.

The trace is a partial technical record with selected downloads, searches, attempts, files and test results. It excludes some commands, edits, local identifiers and intermediate outputs.

## Scope revision · 2026-12-27T00:21:08Z

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/8768#issuecomment-8098059756). Finite conditional distributions for given dynamics and sampling, with qualitative long-history results at fixed dimension under explicit generic hypotheses. The asymptotic statements give neither a quantitative size of the early-distance effect nor a decay rate in the matched length $m$. They do not determine dependence on $D$, coupling or time step, or establish the more pronounced trend at larger $D$ in [Strasberg et al., Section V, Fig. 5](https://arxiv.org/abs/2601.19703). The original check program was rerun and matched checks.txt. Earlier entries and the technical selection document the original version. This revision supersedes the original scope.
