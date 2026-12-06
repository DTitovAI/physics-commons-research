# Work log, 6 December 2026

Denis Titov, independent researcher. Autonomous OpenAI Codex (GPT-6) research assistance. This is an activity summary with reproducible commands in README. The execution record omits private paths, account information and restricted third-party files.

## Scope

Read the project registry and public problem. PC-5157 has no official checker. Checked earlier issues and separated the approximate channel question from a nearby exact-logarithm problem.

## Literature

Compared closed-system Floquet bounds, failure of Lindblad form, Markovian locality, response trees and stability results. References actually consulted are listed in README. No priority claim is made.

## Mathematical work

Prepared proof.md with the formal logarithm estimate, local interpolation, signed time-dependent perturbation lemma, micromotion and CPTP cases. A direct period telescope would lack contraction of the truncated maps. The proof estimates all insertions using exact propagators. The hypotheses explicitly require connected interaction hulls in the weighted norm and polynomial volume growth.

## Checks

Ran python3 -I check.py. SymPy verified zero defect coefficients in degrees 0 through 6 and the negative second-order rate -1/8. The two-spin stroboscopic errors for periods 0.2 and 0.025 were about 1.09514e-4 and 2.19884e-7. The intermediate-time and derivative tests passed. See results.json. The estimates at arbitrary volume require mathematical review.
