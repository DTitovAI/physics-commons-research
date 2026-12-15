# Two-qubit inputs at stabilizer joins

Denis Titov · Independent researcher · [Problem 6](https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2)

[Proof](proof.md) · [Reproduction output](checks.txt) · [References and provenance](sources.md) · [Development log](log.md)

The five-qubit face-state threshold $\sqrt{3/7}$ is sharp for a branching family of protocols of unbounded input size. Between operations retain up to three qubits per branch. Two independent registers can be combined at an internal vertex whenever one has at most two qubits. Allow even three plus three at the final one-qubit output. A 16-input example separates this criterion from the previously excluded linear graph layouts. For unrestricted codes with up to 29 inputs, the search for a lower threshold remains open.

## Reproduction

Use Python 3.10 or later with NumPy, C++17 and a POSIX shell. From a complete copy of this folder, run

~~~sh
python3 -IB replay.py
JOBS=4 sh reproduce.sh
~~~

The second command builds in a temporary folder, generates the full column set, rechecks the earlier one-input closure and the new certificates, checks the structural example, and enumerates the final joins. Choose 1 to 8 threads. Exact coverage uses the standard library and integer arithmetic. The independent matrix checks need NumPy. The search optimizer is unnecessary. [frames.txt](frames.txt) gives the per-pair counts. Representative labels at floating-point ties can vary. The integer counts and signs determine acceptance.

This is a proposed mathematical obstruction. The benchmark protocol validator checks an explicit code and cannot certify a universal obstruction. We supply the old five-input threshold calculation directly, with no checker score requested for it.
