# A quantitative obstruction to 543-term approximations of AME(8,4)

Denis Titov · Independent researcher · [Problem 78](https://openrsi.foundation/openrsi-physics/#task-frontier-ame-8-4)

[Proof](proof.md) · [Moment tests](tests.md) · [References and dependencies](sources.md) · [Log](log.md)

For every pure state, in every local orthonormal product basis, the mass outside its 543 largest coefficients plus its worst balanced-cut trace distance from the maximally mixed state exceeds $10^{-25}/512$. The bound is small. It is an explicit stability radius for a combinatorial obstruction, with no practical noise tolerance claimed.

The classical theorem gives a stronger structural conclusion under a small-error hypothesis. Truncate, round in units of $1/512$ and obtain an exact index-two array of strength four. Orthogonality with error then forces distance four. The last exclusion uses Bo Chen's classification. The result leaves arbitrary larger supports open.

## Verification

Use Python 3.10 or later, standard library only. Run these commands in this folder.

~~~sh
python3 -IB check.py
python3 -IB second.py
python3 -IB replay.py
~~~

[check.py](check.py) verifies the integer separations, perturbation allowances and rational budgets. [second.py](second.py) checks the original exact finite separations by another enumeration. For the external array result run the pinned verifier in [sources.md](sources.md) separately. [Stability.lean](Stability.lean) checks scalar budget lemmas and the odd-cycle phase contradiction, with Lean 4.35.0 and Mathlib as specified in [lean-report.json](lean-report.json). Run it with the command in that report from a matching Mathlib environment. The rounding and array arguments remain written. There is no benchmark score or claim of a full solution.
