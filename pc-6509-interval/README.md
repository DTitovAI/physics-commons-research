# PC-6509 · Transport in the one-dimensional interval Riesz gas

Denis Titov (Independent researcher) · 14 December 2026 UTC · AI-assisted written submission

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6509) · [Proof](proof.md) · [Exponential tails](tails.md)

**Proposed full solution by disproof.** For $-1<s<0$ and every $\beta>0$, every limit specified in the question admits a stationary ordered matching to a randomly shifted unit lattice with mean squared displacement at most $C_{-s}/\beta$. Unit cells give finite absolute transport cost to Lebesgue measure. Thus neither a positive transport threshold nor the alternative of infinite cost at all temperatures holds.

## What needs checking

1. The finite Gibbs law has the uniform background on an interval throughout. The [periodic estimate of Pei](https://arxiv.org/pdf/2609.28503) motivates the network argument. The interval calculation requires separate control of the mean locations.
2. In §§2–4 a change of one particle has sublinear free energy cost. A second coupling of the two laws controls the difference of neighboring mean gaps. The count discrepancy fixes their local average.
3. In §5 nested intervals of labels bound the variance. In §6 near-unit **mean** spacings make sampling a label and a unit phase equivalent in the limit to sampling a spatial position. Repeating a sampled box is justified there only for local observations.
4. The [supplement](tails.md) obtains exponential tails and bounded number variance. The answer to [Conjecture 2.8](https://arxiv.org/pdf/2510.17257#page=10) uses only the main proof.

## Reproduction

From this directory run Python 3 with NumPy (tested with 2.3.5), with assertions enabled. Run Lean 4.35.0 in a Mathlib project at the revision in [the compiler report](lean-report.json), with the Lean source at the project root or its path supplied to the command.

~~~sh
python3 -IB check.py
python3 -IB replay.py
lake env lean IntervalGas.lean
~~~

* [Finite tests](check.py) · [Expected output](check.txt). Exact rational checks of the projected counts, discrepancy and root comparison. Floating-point checks of the energy inequalities, grounded network and a two-particle quadrature with the chamber Jacobian.
* [Lean](IntervalGas.lean) · [Report](lean-report.json). Eight supporting algebraic statements. No official checker score is claimed. The public milestone is for the opposite (affirmative) answer.
* [Log](log.md) · [Timestamped technical selection](actions.jsonl) · [File reconstruction](replay.py). Reconstruction checks the file history offline.

Independent review of the infinite-volume proof and its relationship to earlier results is requested. No uniqueness or equality of infinite-volume ensembles is asserted.
