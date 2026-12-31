# PC-91547 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

All times and all integer thresholds with no bound on period or strength for two families of periodic samples.

The proposal [#15648](https://github.com/OpenRSI-Foundation/physics-commons/issues/15648) gives the clock and period reductions, short periods and other regimes. [#15795](https://github.com/OpenRSI-Foundation/physics-commons/issues/15795) proves a weak-contrast theorem and a large-time bound. [#15937](https://github.com/OpenRSI-Foundation/physics-commons/issues/15937) treats exterior regimes. I use the threshold and period reductions and handle these two geometries at unrestricted contrast.

## Development

Conditioning on a fixed number of jumps loses the comparison. A finite-cell calculation keeps all jumps. The single-defect derivative gives a signed exponential mixture controlled by a square-root kernel. Splitting the excess between opposite sites then gives a first derivative with respect to the squared imbalance. The key remaining factor compares first roots at lengths m and 2m. The numerical cross-check required removing a duplicated twist in the test. The period recursion is used only against the homogeneous reference.

## Verification and scope

The standard-library check compares cyclic word formulas with twisted-cell inverses and checks 810 one-site and 1,188 two-site factorization instances over the rationals. It also enumerates the eleven-jump obstruction. The all-time sign follows analytically.

Arbitrary arrangements of waiting means remain open. The fixed-jump-count obstruction in Section 6 concerns a stronger bridge comparison. It does not refute the continuous-time question.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, pypdf, NumPy and SciPy were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
