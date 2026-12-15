# Invariant rotor correlations at high temperature

[Problem 64](https://openrsi.foundation/openrsi-physics/#task-frontier-on-rotor-griffiths2) · Written partial result

[Main proof](proof.md) · [Two bond powers](bonds.md) · [One cycle](cycle.md) · [Comparison](sources.md) · [Development log](log.md) · [Selected technical actions](actions.jsonl)

For a complete positive interaction network of any fixed finite size and spin dimension, one sufficiently high temperature range gives strict positivity for every pair of nonconstant invariant polynomials with nonnegative coefficients. The range can be chosen uniformly for relative couplings in a compact positive interval. There are two further results.

* On **any finite network**, once total coupling is small enough for the size and dimension, every pair of individual positive integer bond powers has nonnegative covariance. Zero interactions and arbitrary ratios are allowed. The proof gives a criterion for strict positivity. This also covers sums of individual powers with nonnegative coefficients. Products across bonds are treated under the other hypotheses in the main proof.
* For general insertions, all coefficients of the unnormalized covariance are nonnegative when the interaction multigraph contains at most one independent cycle. If the product of the insertions has 2k odd vertices, all total orders through k+3 are covered, including a separate calculation with an extra copy of a triangle side.

General temperatures remain open. Neither a quantitative temperature threshold nor a counterexample is claimed.

## Checks

From this folder with standard Python 3.9 or later run

```sh
python3 -IB check.py
python3 -IB colors.py
python3 -IB loops.py
python3 -IB circuits.py
python3 -IB cores.py
python3 -IB audit.py
python3 -IB regression.py
python3 -IB replay.py
```

* [check.py](check.py) uses rational spherical contractions. Compare [checks.txt](checks.txt). It exhausts the indicated coefficients for all pairs of positive degrees through three on four sites at dimensions three and five, with extra repeated-edge tests.
* [colors.py](colors.py) independently expands Cartesian coordinates in dimensions three, four and five, including all four types in Section 6. Compare [colors.txt](colors.txt).
* The finite four-regular bases in the cycle proof are checked by [loops.py](loops.py) and [circuits.py](circuits.py). Compare [first output](loops.txt) and [second output](circuits.txt).
* The finite terminal graphs in the arbitrary-network proof are checked by [cores.py](cores.py) and [audit.py](audit.py). Keep the [polynomial data](cores.txt) next to the second script. Compare the [audit output](audit.txt).
* [regression.py](regression.py) imports the adjacent check.py. It tests the extended order range, all minimal bond supports on five labelled sites for the three terminal arrangements and six-site transfer identities. Compare [regression output](regression.txt).
* [replay.py](replay.py) reconstructs file versions from normalized edits. It does not execute commands from the log.
* In a Lean 4.35.0 Mathlib project run `lake env lean Scalars.lean` on the [auxiliary lemmas](Scalars.lean). See [compiler report](lean-report.json) for the library revision. These check local algebra, including the fourth-order expressions, doubled-cycle comparison and transfer factors. The graph, measure, limiting and convergence arguments are written proofs.

No negative example is submitted to the official counterexample checker. The sample calculations test the derivation and carry no benchmark score.
