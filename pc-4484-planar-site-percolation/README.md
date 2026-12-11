# Site percolation on planar graphs of minimum degree seven

The [written proof](proof.md) gives an upper bound of 4/9 for graphs with an isolated end, further criteria involving triangles and finite cuts, and an exact threshold for a 7-regular tree of octahedra with uncountably many ends. The ambient graph need not admit a proper plane embedding.

Run the example verification with Python's standard library.

```sh
python3 -B octahedron.py
```

Run the four supplementary algebraic proofs in a Lean installation with Mathlib.

```sh
lake env lean /path/to/CutEstimates.lean
```

The [Lean replay](lean-check.json) verifies the algebraic consequences of the finite cut and triangle inequalities, the sparse-component estimate and the branching determinant identity. The planar and probability arguments are in the manuscript. The [registered benchmark](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-004484/environment/task/task.md) requires the strict half bound for all graphs in the problem. On the written submission the [official checker](check_output.txt) reported a missing full Solution.lean and returned no score. These materials are a partial written result for mathematical review. [Log](log.md) · [Public verification record](trace.jsonl)
