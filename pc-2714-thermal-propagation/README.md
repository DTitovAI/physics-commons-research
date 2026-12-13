# PC-2714 · A thermal light cone with a logarithmic loss

[Proof](proof.md) · [Scope and prior work](sources.md) · [Work log](log.md)

At every fixed finite positive inverse temperature, propagation over distance $r$ takes at least order $r/(\log(2+r))^{3-\alpha}$ at fixed nonzero tolerance, with $2<\alpha<3$. A polynomially small error holds on that scale. The exact linear question remains open.

## Local checks

Run the first command with Python 3 and NumPy, the second with standard Python 3, and the last in a Lean 4 project with Mathlib and a path to the source. The tested Lean and library versions are in [lean-report.json](lean-report.json).

~~~text
python3 -IB checks.py
python3 -IB scales.py
lake env lean Chain.lean
~~~

The [finite-matrix tests](checks.py) cover noncommuting tilts, cut comparisons, real-time evolution and the symmetric norm inequality. [Discrete checks](scales.py) exercise block geometry and exponent choices. See [checks-output.txt](checks-output.txt) and [scales-output.txt](scales-output.txt). The seven [Lean lemmas](Chain.lean) verify scalar reductions. They leave the statistical mechanics, operator estimates and full theorem to the written proof. No official checker verdict is claimed.

[Technical trajectory](trace.jsonl) contains selected UTC records of source comparisons, file creation and checks. File events include payloads and SHA-256 digests. To replay, apply write, append and any replacement events to relative paths in chronological order. Non-file records use normalized inputs and results. This is a selected technical record. Local identifiers are removed.
