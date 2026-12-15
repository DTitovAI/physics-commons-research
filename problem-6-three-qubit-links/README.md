# Six noisy inputs suffice for the three-qubit outputs of a stabilizer tree

Denis Titov · Independent researcher · [OpenPhysics-Bench Problem 6](https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2)

[Proof](proof.md) · [Exact checks and diagnostics](checks.txt) · [Sources and scope](sources.md) · [Development log](log.md)

At the Bravyi–Kitaev face threshold, take a binary tree of stabilizer operations with independent inputs, up to three qubits on each link and postselection of positive probability. At every internal node both incoming registers may have three qubits. Even an initial joint block of seven inputs is allowed.

* The threshold $\sqrt{3/7}$ is sharp for this class, with no bound on total input count. In particular an improving code must have a pure Choi graph of rank-width at least four, counting its output vertex. [One example](beyond.py) also excludes a specific graph of rank-width four.
* **The normalized three-qubit output states have an exact description.** With classical mixtures, every such state at the threshold can be prepared from at most six copies per attempt. Five sometimes fail, with trace distance exceeding $1/30500$ for the explicit state $E$. There are nine Clifford orbits of extreme points. See [Section 8](proof.md#8-smallest-exact-resource-bound-for-the-output-state) for the copy minima. Success probability can change.
* This is a partial result. The unrestricted problem asks for an improving protocol on at most 29 inputs. We give no such code and claim no protocol score. The obstruction needs mathematical review.

## Reproduction

Use a modern Clang with vector builtins and 128-bit integers, C++17, Python 3.10 or later, NumPy and a POSIX shell. SciPy is optional for additional candidate searches. Run in this folder.

~~~sh
python3 -IB replay.py
QUICK=1 sh reproduce.sh
JOBS=4 sh reproduce.sh
~~~

The first command checks the development record against the files. The short run regenerates the product columns, verifies the smaller reductions, checks the separating graphs, counts the signed cases, tests the seven-input calculation and verifies all orbit witnesses. It omits the main closure enumeration needed for the full theorem. The last command performs the entire calculation in a temporary directory and may take many minutes. No network access or external data are needed. Keep assertions enabled.

The main scan uses integer or exact quadratic-ring acceptance tests. Its floating-point routines propose weights. A return code of 2 from that step signals cases awaiting exact reconstruction, handled by the script before it reports success. The number of proposals accepted by each search method can vary by machine. The [fixed-point counts](orbits.txt) and the final number of resolved cases must agree. If a new residual case arises, [recover.py](recover.py) attempts a fresh search with SciPy and verifies it exactly. An unresolved case aborts the script. Direct complex-matrix checks are diagnostics.

The supplied references distinguish previously published calculations from the present extension. Public review should focus on the two-register reduction, the signed symmetry action, the output classification and the scope of the six-copy bound.

