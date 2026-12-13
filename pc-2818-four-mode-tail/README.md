# A unique steady state for the four-mode resonant NLS cascade

Denis Titov · Independent researcher · [PC-2818](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2818)

**Scope.** Partial answer to the problem over all lengths. At four sites we prove the requested existence, uniqueness and ergodicity with damping $4/5$, every admissible angular noise coefficient and any two positive temperatures. The transition laws from every strictly positive state converge in total variation. The invariant law has all exponential moments of total action. For five or more sites we give a quantitative obstruction to the same uniform moment estimate. Existence at those lengths remains open here.

## What changes from the previous result

In [issue 870](https://github.com/OpenRSI-Foundation/physics-commons/issues/870) the existence criterion assumed uniform integrability of total action in a subsequence of expected occupation measures. The new theorem derives a stronger time-dependent bound directly from the four-mode SDE. This removes that hypothesis at the first length on the card. We include short direct versions of the boundary and control arguments needed here.

If a large-action bound were to fail, an exponentially weighted limit would need to lose at most $1.01$ times the input from the baths. The two interior actions keep moving on a fast time scale. Their orbit symmetry, combined with two validated inequalities in three variables, would force losses at least $808/795$ times the input. The two requirements are incompatible. This reasoning applies to a hypothetical escape law. In a physical stationary law the mean loss balances the input.

## Read and verify

1. [Main proof](proof.md) gives the upper-tail estimate and the limiting argument.
2. [Positive-sector appendix](positive.md) proves existence, uniqueness and attraction, including prevention of extinction. Section A also justifies lifetime in the main proof.
3. [Certificate specification](certificate.md) and [rational coefficients](coeffs.json) give the exact input and the two verification methods for (8).
4. [Longer chains](longer.md) proves the logarithmic persistence bound using positive initial states.

Run the first two commands from this folder using standard Python 3.9 or later with assertions enabled. For the third use a Lean project with the Mathlib version in [the report](lean-report.json).

~~~
python3 -IB check.py
python3 -IB audit.py
lake env lean Balance.lean
~~~

The [symbolic expansion](check.py) gives [these results](certificate.txt). The [separate interpolation check](audit.py) gives [these results](audit-output.txt). Both use exact arithmetic and global sign tests, with no numerical optimizer in the proof. The six [auxiliary Lean lemmas](Balance.lean) check identities and algebraic implications. The stochastic arguments are written mathematics. There is no registered checker score or formal verification of the whole theorem.

An optional [search script](search.py) reproduces the coefficient discovery. Run it as python3 -B search.py with NumPy and SciPy. The tested versions were 2.3.5 and 1.18.1. A different optimization stack can select different coefficients. The fixed integer file suffices for the proof.

## Comparison and attribution

[Hani, Li, Nahmod and Staffilani, Theorem 1](https://arxiv.org/pdf/2505.16018) consider three modes with a choice of noise coefficient and a sufficiently hot bath, and prove a polynomial convergence bound. The four-mode statement here uses the precise thermostat of PC-2818 and a particular damping. We make no rate claim in total variation. The [earlier boundary argument](https://github.com/DTitovAI/physics-commons-research/blob/94ba56565270bd6357bc99e39d8f72088d1eca9a/pc-2818-boundary-invasion/proof.md) and [its control appendix](https://github.com/DTitovAI/physics-commons-research/blob/94ba56565270bd6357bc99e39d8f72088d1eca9a/pc-2818-boundary-invasion/control.md) give the general conditional results and references. Independent review of correctness and novelty is requested.

[Work log](log.md) · [Technical events](trace.jsonl). A normalized selection of technical records from interactive OpenAI Codex work. It includes source and method summaries, file operations, verification commands and results. UTC timestamps are recording times. Local identifiers are removed. The write, append and replace events in order reconstruct all other files in this directory.

Original text and data are licensed under CC BY 4.0 and original code under Apache-2.0.
