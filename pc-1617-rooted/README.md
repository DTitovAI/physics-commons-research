# PC-1617 · Counting sign domains from local random waves

Denis Titov (Independent researcher) · 14 December 2026 UTC · AI-assisted written submission

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1617) · [Main proof](proof.md) · [Qualitative alternative](alternative.md)

**Proposed full solution.** Under the prescribed Berry local limit, the nodal count in wavelength units converges to the Nazarov–Sodin density per unit volume in all the dimensions asked about. The rescaled count of domains of diameter greater than $2Rh_n$ has limsup at most $C_d/R$. The proof also quantifies the effect of uniform error on the observed ball.

Pick a uniform point and assign the reciprocal volume of its component in wavelength units. Every domain then contributes equally. Cutting the component at the observation sphere and capping the charge gives a bounded upper estimate. In the limiting Gaussian wave, roots that reach the sphere have small total charge by counting sign patches on a smaller sphere. No assumption excluding percolation is made.

The [main proof](proof.md) states the precise cutoff, normalization, prior results, regularity checks and order of limits. The [alternative argument](alternative.md) only needs one-sided continuity for the upper bound. Both rely on the same root identity. Neither establishes the local Berry hypothesis for a billiard.

## Reproduction

From this directory, use Python 3.9 or later with assertions enabled. For Lean use 4.35.0 in a Mathlib project at the revision in [the compiler report](lean-report.json), with the Lean source at the project root or its path supplied to the command.

~~~sh
python3 -IB check.py
python3 -IB replay.py
lake env lean Rooted.lean
~~~

* [Finite checks](check.py) · [Expected output](check.txt). The discrete tests compare full connectivity with rooted searches for every ternary pattern on a 3 by 3 grid and for 3D examples including a narrow neck. The discrete boundary is the inner vertex layer. Cube product modes check nonescape against exact subinterval counts in the maximum norm.
* [Lean file](Rooted.lean) · [Report](lean-report.json). Two finite charging statements and four real inequalities were compiled. These checks do not formalize the Gaussian estimates, PDE or convergence theorem. No official benchmark verdict is claimed.
* [Technical log](log.md) · [Timestamped selection](actions.jsonl) · [File reconstruction](replay.py). The reconstruction checks the stored development actions against the files. It does not execute arbitrary recorded commands.
