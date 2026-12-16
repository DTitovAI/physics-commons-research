# Problem 7 · Geometry at length 24

Denis Titov · Independent researcher · AI-assisted partial result

The main claim is [a three-dimensional local family for real octonion multiplication](proof.md) with finite fibers modulo equivalence. The [separate commutator formula](split.md) uses 19 products for $3\times3$ matrices with two scalar parameters. Neither length is asserted to be optimal or a first achievement. The octonion certificate proves real existence. The official rational submission covers the split Lie bracket only.

## Reproduction

From this directory, use Python 3.12 with assertions enabled. The four proof checks need only its standard library.

```sh
python3 -B certify.py
python3 -B family.py
python3 -B audit.py
python3 -B split.py
```

The first two verify existence and the rank of the augmented differential. The third tests the multiplication table, derivatives, determinant signs and a negative control. The fourth proves the polynomial identity and regenerates the rational submission. Run `python3 -B example.py` with NumPy for a floating point illustration of all 24 products. The optional example returns the factors from `main()`. See [the log](log.md) for the derivation and prior work.

The unmodified [OpenPhysics-Bench checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/physics-algebra-tensor-rank) was run locally on `submission`. Its [output](check_output.txt) gives L2 and 3.0 for the 19-term rational example. It gives no verdict on the real family or its dimension. [SHA256SUMS](SHA256SUMS) covers the files except the manifest itself. The [technical event selection](trace.jsonl) records the path from exploration to certificate.
