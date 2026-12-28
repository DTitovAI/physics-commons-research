# PC-625 · Bounding the simple-cubic Ising pressure from a finite set of moments

**Partial result.** From the first N−1 Lee–Yang moments we obtain a common zero-field pressure interval of width at most 1/N at every temperature for the infinite lattice and periodic cubes of side at least max(3,N). A mixed formula restores the first N−1 orders of the high-temperature series. A second polynomial sequence recovers spontaneous magnetization and disordered susceptibility by two normalizations of its positive differences. The same field comparison together with infrared control gives uniform periodic pressure error o(1/L).

[Proof and references](proof.md) · [Adversarial checks](audit.md) · [Development log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)

This addresses the analytic representation part of [PC-625](https://openrsi.foundation/openrsi-physics/#commons/p/PC-625). The key comparison is with [Li, Li, Qi and Sun](https://arxiv.org/abs/2612.31314), especially (5.20)–(5.23) and §§7–8. The other inputs are [continuity](https://arxiv.org/abs/1311.1937), [sharpness and the field inequality](https://arxiv.org/abs/1502.03050) with the [correction](https://doi.org/10.1007/s00220-018-3118-8), the [infrared bound](https://arxiv.org/abs/math-ph/0610025) and the [classification of invariant states](https://arxiv.org/abs/1710.07608). No claim of D-finiteness, non-D-finiteness or a fixed-dimensional closed form is made. Generating high orders remains expensive.

## Reproduction

From this directory with Python 3.9 or later and assertions enabled, run

```sh
python3 -B moments.py
python3 -B certify.py
python3 -B hybrid.py
python3 -B stress.py
```

The first three calculations use integer and rational arithmetic. The last includes illustrative numerical diagnostics. Compare with [moments](moments.txt), [bounds](certify.txt), [mixed truncations](hybrid.txt) and [stress tests](stress.txt). The parameters in the examples are exact inputs, not fitted material constants. The pressure is dimensionless and equals minus inverse temperature times the bulk free energy per spin.

The [task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000625) registers a separate Lean milestone for the partition function per spin. No Lean proof is supplied. To reproduce the [negative checker output](check_output.txt), run the unmodified checker from this directory with a relative submission argument, replacing the path to the task with its local location.

```sh
python3 -I -B /path/to/PC-000625/tests/verifier/check.py submission
```

Denis Titov · Independent researcher. AI assistance with derivation, testing and writing. Text and data under CC BY 4.0, code under Apache-2.0.
