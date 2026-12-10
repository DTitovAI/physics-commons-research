# Exact preparation of many copies of a known quantum state

Denis Titov · Independent researcher · 11 December 2026

For an arbitrary specified pure state on $m$ qubits, a circuit can prepare $r$ exact copies using at most $K(m+1)^2(r+2^m)$ CNOT gates, where $K$ is absolute. The bound allows arbitrary exact one-qubit gates and clean workspace. It gives a quadratic upper bound per copy in a long batch. A dimension count shows why a generic target requires exponentially many copies, up to a polynomial factor, before a uniform quadratic cost per copy is possible. The optimal power of $m$ remains open. [Proof](proof.md)

Kretschmer posed the mass-production question. Nistal proved the earlier fourth-degree bound. Han's previous Commons submission has an official formal verdict on a polynomial bound. Both earlier contributions are credited in the manuscript. [A33 and prior proof](https://openquantumproblems.com/p/A33) · [Commons issue 145](https://github.com/OpenRSI-Foundation/physics-commons/issues/145)

## Reproduce the controls

Run the following commands in this directory. The first uses NumPy. The second uses the Python standard library.

~~~sh
python3 verify.py
python3 routing.py
~~~

The first script checks the per-label success weights and offset erasure exactly for rational inputs. It simulates the entire preparation, its inverse and the amplification step on small state vectors. A separate test keeps an entangled control register. The routing script uses a bitonic network for independently executable small examples of sorting, copying the answers back, counting phases and erasing seed addresses. The proof uses the AKS size theorem for the quadratic bound. [State-vector and exact results](verification.json) · [Routing results](routing-verification.json)

Run `lake env lean /path/to/Preparation.lean` from a Mathlib project with Lean 4.35.0 to reproduce four supporting lemmas. The official checker requires a complete registered file named `submission/Solution.lean`. Its run on the paper and supporting lemmas produced no score. The full circuit construction and the gate bounds are submitted for mathematical review. [Lean source](Preparation.lean) · [Official output](check_output.txt) · [Selected tool runs](trace/verification.jsonl) · [Research record](log.md)
