# The scalar characteristic module of flat polynomial curvature gravity

For arbitrary real polynomial Ricci-scalar and Weyl form factors in the four-dimensional purely quadratic-curvature action, the proof gives both scalar invariant factors at each nonzero spatial momentum. It determines exactly when a null double chain splits and proves that the split pair has opposite residue signs whenever the two form factors are nonzero at the cone. The sixth-order example takes a = −1/3. The submitter’s replay of the separate OpenPhysics-Bench example gives derivative order 6 against the package reference of 4. The scientific claim is the fixed-momentum scalar theorem. [Reproduction files and SHA-256 digests](reproduction.md) [Proof](proof.md) · [Submitter’s benchmark output](check_output.txt)

## Reproduction

Use Python 3.12 and SymPy 1.14. Run from this directory with the original checker and its adjacent records file.

~~~sh
python factors.py
python -I /path/to/original/tests/verifier/check.py submission
~~~

[Registered verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000049/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, computation and writing.
