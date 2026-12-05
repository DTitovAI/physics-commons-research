# Oppositely directed kagome strip edges and the obstruction to a full-gap window

For the fixed 12-row pumped kagome strip, the submitter’s replay of the OpenPhysics-Bench checker certifies a common edge-mode window of width 0.376280 in hopping-frequency units, from 3.000040 through 3.376320. A separate proof bounds every possible admissible window by 0.376388. It also locates the finite-strip minigap between the twelfth and thirteenth bands to one micro-unit per endpoint. A second window on the other side of the minigap has certified width 0.203850. [Proof](proof.md) · [Submitter’s benchmark output](check_output.txt)

## Reproduction

Use Python 3.12, NumPy, SciPy, mpmath and python-flint 0.9.0. Run from this directory with the original checker and its adjacent records file.

~~~sh
python window.py 3000040 3376320 submission/certificate.json
python -I /path/to/original/tests/verifier/check.py submission
python window.py 3419500 3623350 supplemental/upper-window/certificate.json --above-minigap
python -I /path/to/original/tests/verifier/check.py supplemental/upper-window
python gap.py --save strip_gap.json
python localization.py --save localization.json
~~~

[Registered verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000409/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, computation and writing.
