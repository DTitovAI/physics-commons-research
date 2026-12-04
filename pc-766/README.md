# Sharp coherent CTEM onset and reentrant instability with spectral broadening

The exact threshold for a growing zonal-flow perturbation on the prescribed coherent parameter box is 12.5. The frozen stationary comparison is 30. The optimal admissible 32-cell certificate gives A/L3 and 12.500253873081878. For a prescribed Lorentzian distribution of independent sideband detunings, the response closes exactly. At fixed drive 19 and damping and center detuning 3, increasing the linewidth produces two disjoint unstable intervals. [Proof](proof.md) · [Official verdict](check_output.txt)

## Reproduction

Use Python 3.12 and SymPy. Run from this directory with the original checker and its adjacent records file.

~~~sh
python onset.py
python dispersion.py
python -I /path/to/original/tests/verifier/check.py submission
~~~

[Registered verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000766/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, computation and writing.
