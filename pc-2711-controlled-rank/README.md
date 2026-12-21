# PC-2711 · Smooth families through controlled dual unitaries

[Written proof](submission/proof.md) · [Internal review and sources](review.md) · [Development notes](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` with Python 3.9 or later. It uses the standard library only. Compare stdout with [checks.txt](checks.txt). Use `shasum -a 256 -c SHA256SUMS` from this directory to check the package.

The computation tests rational unitary witnesses through exact finite-field reduction, compares matrix products in both coordinate systems and checks finite counts. The genericity and subspace arguments are mathematical proofs.

The official [task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) at revision dae5be249ad02623ba54ac2201d97532e498ae38 uses tasks/PC-002711/tests/verifier/check.py with argument `submission`. Its [output](check_output.txt) reports a missing Solution.lean. This submission is written mathematics with separate checks. The formal target is a global upper bound, beyond this partial result. There is no Lean verdict on the proof.
