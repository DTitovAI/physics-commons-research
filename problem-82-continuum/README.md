# A continuum of settings at two-thirds efficiency

[Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) · Written partial result · Denis Titov

[Proof](proof.md) · [Prior work](sources.md) · [Development](log.md) · [Technical record](actions.jsonl)

At symmetric detector efficiency $2/3$, for every fixed pure two-qubit state, one shared-randomness model covers every pair of measurement axes within $2\arctan(1/20)$ of their Schmidt axes, up to outcome swaps. Its setting count is unrestricted. It includes binary effects on those axes and all nine outcomes, including erasures. Across states and menus the efficiency infimum is sharp in this family. The general question at $33/50$ with unrestricted directions is open.

## Reproduce

Run with Python 3.9 or later and assertions enabled. No third-party libraries are required for these three commands.

~~~sh
python3 -IB check.py
python3 -IB tables.py
python3 -IB replay.py
~~~

* [Exact margins](check.py) and [output](checks.txt) use rational arithmetic, including bounds on the circle constants. The displayed angle in degrees is approximate.
* [Full table test](tables.py) and [output](tables.txt) build finite local models for ten pairs of menus, with amplitude ratios down to $10^{-9}$ and up to 36 by 34 settings. They compare 64,071 cells in 7,119 tables to the Born probabilities with independent losses. The error is scaled by bounds for the small outcomes as specified in the test. It stays below $3\cdot 10^{-11}$ on that scale. The samples check implementation and arithmetic. Uniformity comes from the proof.
* [Auxiliary Lean file](Bounds.lean) and [local report](lean-report.json) cover 12 scalar lemmas. Run `lake env lean Bounds.lean` in a Mathlib project with the recorded versions. The full probabilistic construction is a written proof.
* [File replay](replay.py) reconstructs recorded versions in memory without running commands from the development record.

No violating witness or official benchmark score is claimed.
