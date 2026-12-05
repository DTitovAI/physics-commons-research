# Sharp coherent CTEM onset and reentrant instability with spectral broadening

The exact threshold for a growing zonal-flow perturbation on the prescribed coherent parameter box is 12.5. The maximum of Chen and Chen’s published stationary-neutral criterion on the chosen box is 30. Under the stated finite-certificate rules the optimum is 12.500253873081878. The submitter reproduced this number with the pinned OpenPhysics-Bench package. [Reproduction files and SHA-256 digests](reproduction.md) For a prescribed Lorentzian distribution of independent sideband detunings, the response closes exactly. At fixed drive 19 and damping and center detuning 3, increasing the linewidth produces two disjoint unstable intervals. [Proof](proof.md) · [Submitter’s benchmark output](check_output.txt)

## Reproduction

Use Python 3.12 and SymPy. Run from this directory with the original checker and its adjacent records file.

~~~sh
python onset.py
python dispersion.py
python -I /path/to/original/tests/verifier/check.py submission
~~~

[Registered verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000766/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, computation and writing.
