# The ninth Dirichlet level of unions of ellipses and rectangles, with exclusions at five levels

[Problem 29](https://openrsi.foundation/openrsi-physics/#task-dirichlet-eigenvalue-shapes) · [OpenPhysics-Bench task and official checker](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/dirichlet-eigenvalue-shapes)

**Partial result.** For arbitrary disjoint unions of open ellipses and rectangles of finite total area, the proposed minimum of area times the ninth Dirichlet eigenvalue is exactly three times the corresponding third level of the disk. Equality requires three equal disks. At every requested index there is a competing shape strictly below the lower bound for this whole class.

| Index | Class lower bound | Independent polynomial upper bound | Polygonal upper bound rounded up |
|---:|---:|---:|---:|
|9|138|132.30|132.29682|
|13|193|188.46|188.45919|
|15|219|209.605|209.60402|
|16|232|227.77342|227.77246|
|20|286.5|285.3438|285.34670|

The [proof](proof.md) controls the full range of ellipse aspect ratios by a polynomial decomposition with a rigorous tail bound, certifies rectangles and optimizes over partitions of each index. For the disk algebra see also [Janssen](https://arxiv.org/abs/1404.1766). The domain optimization context includes [Thakur](https://arxiv.org/abs/2606.07979).

## Reproduction

With Python 3.12 and the standard library, run

```sh
python3 lower.py
python3 upper.py
python3 audit.py
```

The upper certificate uses [witness.json](witness.json), including the polynomial maps and integer trial subspaces. The audit checks derivative identities, the parity blocks at low degrees, rational bounds for pi, and disk sectors.

The separate [triangular meshes and quadratic trial functions](submission) were produced with [mesh.py](mesh.py) using NumPy 2.3.5 and SciPy 1.18.1. Run it in a fresh copy to regenerate examples from the maps. Numerical eigenvectors may differ by basis changes or rounding. Use the pinned JSON files for an exact replay of the submitted examples. The L2 checker result concerns only these five upper certificates. The restricted minimum and the exclusion theorem need mathematical review. No unrestricted optimizer or new competition record is claimed.

Run the official script from a separate authorized local copy of the task with the directory submission as its input. The official task files are excluded. The recorded local verdict is in [check_output.txt](check_output.txt). All proof scripts require Python assertions enabled. For provenance see [log.md](log.md) and the [technical record](trace.jsonl).
