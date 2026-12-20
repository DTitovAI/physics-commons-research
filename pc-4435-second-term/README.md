# PC-4435 · Hypersingular Riesz energy on spheres

For each dimension at least two and exponent strictly between d and d+4/5, the proposed expansion has the continued continuous energy as its second coefficient with a power-saving remainder. The proof uses periodic comparison, a variance iteration and exchanges between finite spherical configurations. This is a written partial answer.

- [Proof, definitions, prior results and dependencies](proof.md)
- [Internal review and checks](review.md)
- [Development log](log.md) and [selected technical record](trace.jsonl)

From this directory, run `python3 -I -B check.py` using the Python standard library. Compare with [check.txt](check.txt). Run `shasum -a 256 -c SHA256SUMS` for file integrity. The finite diagnostics do not test the full limits.

The [three arithmetic lemmas](submission/Solution.lean) can be checked in a Lean 4.35.0 Mathlib project with `lake env lean /absolute/path/to/submission/Solution.lean`. The official PC-004435 checker targets all indicated dimensions and exponent ranges and all the requested identifications. To reproduce its invocation from the locally obtained task package, use `python3 -I -B tests/verifier/check.py /absolute/path/to/submission`. The [local output](check_output.txt) reports that its required environment is missing. The auxiliary lemmas alone do not implement the registered target. The task package is not distributed here.
