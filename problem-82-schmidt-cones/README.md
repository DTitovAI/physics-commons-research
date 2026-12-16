# The sharp efficiency threshold in a neighborhood of the Schmidt axes

[Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) · Written partial result · Denis Titov

[Manuscript](proof.md) · [Sources and comparison](sources.md) · [Research log](log.md) · [Technical action selection](actions.jsonl)

For any $n\ge8$, take at most $n$ binary qubit settings per arm, each within Bloch tilt $2\arctan(1/(9n))$ of the local Schmidt axis, up to relabeling. At efficiency $2/3$ the complete table admits a local model for every pure-state Schmidt ratio and arbitrary phases. Within this family the infimum for violation is sharp. For eight settings the sufficient cone extends to slope $3/100$ at $200/303$, hence also at the requested $33/50$. Outside the specified domains the general problem remains unresolved.

## Reproduction

Run from this directory with Python 3.9 or later. No dependencies beyond the standard library are needed.

```sh
python3 -IB check.py
python3 -IB tables.py
python3 -IB circle.py
python3 -IB replay.py
```

* [Exact inequalities](check.py) and [results](checks.txt) check the uniform margins for both theorems, including the corrected quadratic count of private pair blocks and the two counterexamples to the former estimate, using $22/7$ for an upper bound on $\pi$.
* [Rational local tables](tables.py) and [results](tables.txt) compare 5,373 cells for Theorem 1 and 3,015 cells for the larger-ratio branch of Theorem 2 at $200/303$ against complex Born amplitudes. These include both zero-slope control menus, complex boundary slopes and unequal menu sizes. The large-ratio checks construct all nine entries directly and test the joint bound on the total mass. In the small-ratio case the program verifies the five cells involving plus and reconstructs the remaining four by the erasure completion identities. The floor in the layer test uses row minima capped at one, which are at least the analytic floor.
* [Circle blocks](circle.py) and [results](circle.txt) check the finite angular decomposition, double pluses and remaining budgets in six small-ratio examples for Theorem 2, in floating point. Uniformity follows from the inequalities in the manuscript.
* [Bounds.lean](Bounds.lean) checks auxiliary scalar bounds and identities. For the specific Lean and Mathlib versions see [the local report](lean-report.json). Use `lake env lean Bounds.lean` in that environment. The complete probability construction is a written proof.
* [Replay](replay.py) reconstructs recorded file versions without executing any command in the technical record.

No Bell violation is claimed. The official checker expects a violating witness. These local tests imply no official score.
