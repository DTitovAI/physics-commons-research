# PC-1133 · A confined wave with no finite-time eigenvalue

[Proof](proof.md) · [Scope and prior work](sources.md) · [Work log](log.md)

A proposed complete affirmative answer to the uniform-decay question. The field can be nonnegative in every dimension. Its compact spatial supports grow over time. Section 7 treats a separate signed variant. The common-ball nonnegative three-dimensional version of AIM 445 is beyond this result.

## Local checks

Run the following commands from this directory with Python 3. No Python packages are required. Run the last command in a Lean 4 project with Mathlib and a path to the included source. The tested versions are in [lean-report.json](lean-report.json).

~~~text
python3 -IB checks.py
python3 -IB diagnostics.py
lake env lean Pulse.lean
~~~

[Exact arithmetic tests](checks.py) exercise radial formulas, the continuity equation and cutoff arithmetic. [ODE checks](diagnostics.py) compare two integrations on a finite interval. The numerical output is illustrative. See [checks-output.txt](checks-output.txt) and [diagnostics-output.txt](diagnostics-output.txt). The six small [Lean lemmas](Pulse.lean) check algebra, including the sign of the radial drift and the final scalar cutoff inequality. Neither the spectral proof nor the evolutionary argument is formalized. No official checker verdict is claimed.

[Technical trajectory](trace.jsonl) contains selected UTC records of source comparisons, file creation and checks. File events include payloads and SHA-256 digests. These allow replay of the files alongside the trace by applying write, append and any replacement events to relative paths in chronological order. Non-file records use normalized inputs and results. This is a selected technical record. Local identifiers are removed.
