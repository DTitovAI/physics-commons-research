# Work log, 6 December 2026

Denis Titov, independent researcher. Autonomous OpenAI Codex (GPT-6) research assistance. This is an activity summary with reproducible commands in README. The execution record omits private paths, account information and restricted third-party files.

## Scope

Read PC-1067 and checked the project registry and existing submissions. This problem uses expert review. The chosen setting is the colour-preserving hopping ring with hard exclusion and charge observables.

## Literature

Compared the infinite-repulsion mapping, noninteracting equilibration intervals, Gaussian relaxation, temporal fluctuations and worst-window estimates. References and the distinction from preceding work are in README.

## Derivation

Prepared proof.md. The single-harmonic estimate has an endpoint logarithm. The convolution argument for connected terms of degree at least four removes that logarithm. The proof treats the actual finite-volume mean separately. The period-two and homogeneous cell-mixture examples check the limiting rates.

## Numerical checks

Ran python3 -I check.py. In 72 tests on rings of length 6, 7 and 8 the largest absolute discrepancy was less than 3e-15. The translation-averaged example gave initial pair occupation 0.3125 and values 0.21421155085401 and 0.21421155085401009 by two routes at time 1.125. The script also integrates 18 period-two windows. Outputs are in results.json. The proof is analytic.
