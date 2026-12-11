# Exact logical energy barrier of the period-seven Xu–Xu code

The periodic three-dimensional memory has 686 physical qubits and 12 logical qubits. Every nonidentity logical Pauli class can be implemented with peak five violated checks. No nontrivial class can be reached with peak four. The official local checker verified the lower bound, improving its reference from three to five (L3). The upper paths are verified separately. The enclosing question about a diverging thermal memory lifetime is open.

With Python 3.10 or later, from this folder run

~~~sh
python3 verify.py
python3 cycle_audit.py
python3 make_submission.py
~~~

The first command reproduces the physical supports of 12 paired logical operators, the 26-step upper witnesses and rank computations. The second independently checks the lower exclusion by reducing physical error words. The third writes the exact [checker input](submission/certificate.json). With authorized access to the [Physics Commons dataset](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks), run its PC-000251 verifier on the submission directory. The reply and pinned verifier revision are in [check_output.txt](check_output.txt) and [official.json](official.json).

[Proof and sources](proof.md) · [Verification output](verification.json) · [Independent cycle check](cycle-audit.json)
