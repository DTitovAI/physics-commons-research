# Locality with different inclinations at 66% detector efficiency

Denis Titov · Independent researcher  
[Physics Commons, Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) · **Partial result**

Can a pair of qubits violate a Bell inequality at symmetric efficiency 33/50 with up to eight binary measurements per party? This work excludes two classes of experiments. It leaves the unrestricted question open.

1. [Theorem 1](proof.md) covers every two-qubit state if all of one party's nontrivial measurement axes lie in the belt $|a_z|\le57/100$ in an eigenbasis of that party's reduced state. The opposite party's measurements are unrestricted. At efficiency 2/3 the corresponding belt extends to 53/100. Inclinations within a belt can differ and both lists of inputs can be continuous. A shared threshold and a three-outcome response allocation preserve all erasures. [Hand bounds](analytic.md) cover both belts. Integer enclosures also certify eight additional intervals, each to be used as a whole.
2. [Theorem 2](caps.md) treats the state proportional to $2|00\rangle+|11\rangle$ and directions in eight caps of chord radius 1/2500 on each side, including a pole and equator. A finite positive decomposition with reserved mass extends to a continuum even at four vanishing joint entries. It applies at 2/3 and 33/50.

[Comparison, sources and scope](scope.md) · [Development log](log.md) · [Selected technical records](trace.jsonl) · [Local checks](checks.txt) · [File digests](SHA256SUMS)

## Reproduction

From this directory use Python 3.9 or later with assertions on. The proof checks use only the standard library. The numerical diagnostic can vary slightly with the math library.

~~~sh
python3 -IB audit.py
python3 -IB verify.py
python3 -IB reconstruct.py
python3 -IB mixed_check.py
python3 -IB reserve_check.py
python3 -IB caps_test.py
python3 -IB calibration.py
~~~

The first two check rational bounds and outward enclosures. The third checks 2,410 sets of parameters against quantum amplitudes. The next three verify the two decompositions and exact rational rotations. The last validates the eight-input control and its gap polynomial.

The official [problem package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-eberhard-qubit) is required only to reproduce the project's control verdict. Use the path to its own task/check.py below.

~~~sh
python3 -IB /path/to/task/check.py submission
~~~

[The control tensor](submission/witness.json) uses precisely the eight centers in Theorem 2. [Official output](check_output.txt) gives L1, score 0, gap $-7227/6250$ at the target. The program tests a single Bell violation. The conclusions about all Bell functionals for the classes above rely on the proofs.

## Optional certificate search

[Central search](search/mixed8.py) and [reserved search](search/robust8.py) use NumPy and SciPy. Run each in a new working directory. They create mixed8.json and reserve5000.json with exclusive creation. The finite search uses a fixed seed, symmetric pairs of strategies, linear programming and exact rational recovery of the weights. Different solvers may find different supports. The exact checks take the supplied integer certificates as inputs and require neither solver.
