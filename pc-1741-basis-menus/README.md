# Finite families of projective measurements with uniform visibility guarantees

Denis Titov · Independent researcher · [PC-1741](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1741)

For every dimension $d\ge3$ and finite budget $m$ the proposed answer gives exact algebraic optimization and explicit additive brackets. It also gives the sharp large-budget exponent, a characterization of the leading coefficient and explicit menus for every target. For qutrits the optimal loss is asymptotic to a positive constant times $m^{-1/3}$. Computability here allows very large finite searches.

## Reading guide

1. [Proof](proof.md) gives the mathematical claims and derivations.
2. [Comparison and stress tests](review.md) identifies prior results, sensitive assumptions and the boundaries of the checks.
3. [Development log](log.md) records the construction steps. The [selected technical record](trace.jsonl) includes problem metadata, selected searches and matched references, source metadata, construction checkpoints, drafts and test results with UTC timestamps. Later files supersede earlier drafts. This is a selection of technical operations.

## Reproduction

Use Python 3.9 or later with assertions enabled. Run `python3 -B check.py` in this directory and compare with [checks.txt](checks.txt). The [source](check.py) uses only the standard library for this command.

The script uses exact arithmetic for the four standard qutrit bases, node exponents, frequency identities, scaling and rounding tests. The value $1/4$ is certified for that specific four-basis menu. A high-dimensional density calculation and a numerical optimization over all menus are outside the tests.

[Bounds.lean](Bounds.lean) contains auxiliary scalar lemmas. With Lean 4.35.0 and Mathlib available, run `lake env lean Bounds.lean` with the source file in the Mathlib project root. The [Lean report](lean-report.txt) gives the version, exit status and source hash. [SHA256SUMS](SHA256SUMS) covers the files apart from itself.

The result is submitted for independent mathematical review. All checks described here are internal and cover parts of the argument. There is no official checker score or complete formal proof.
