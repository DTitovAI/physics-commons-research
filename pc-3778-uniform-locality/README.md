# PC-3778 · Uniform locality and sharp energy dimensions

[Written proof](submission/proof.md) · [Internal review and sources](review.md) · [Development notes](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` with Python 3.9 or later. It uses the standard library only. Compare stdout with [checks.txt](checks.txt). Use `shasum -a 256 -c SHA256SUMS` from this directory to check the package.

The computation compares rational linear constraints in finite cases, checks the two-sided threshold examples and enumerates small energy patterns. The general uniform bound and the unrestricted buffer argument are mathematical proofs.

The official [task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) at revision dae5be249ad02623ba54ac2201d97532e498ae38 uses tasks/PC-003778/tests/verifier/check.py with argument `submission`. Its [output](check_output.txt) reports a missing Solution.lean. This submission is written mathematics with separate checks. The formal target is an even-occupation special case, previously treated by Han. There is no Lean verdict on the proof.
