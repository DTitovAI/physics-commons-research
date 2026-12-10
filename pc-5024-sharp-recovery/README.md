# PC-5024 · Recovering attainable optical power

Denis Titov (Independent researcher) · 10 December 2026

The physical design maximizing reflectance is identified for all 128 masks and every material value in the registered seven-cell slab, with six exact transitions. The project checker certifies a gap of at least 204,416 ppm throughout [5.163,5.184], 210 times the width of the earlier 204,273 ppm main interval. The representative certificate scores 205,182 ppm (L3). Separately, a passive binary reflecting-port family admits sharp rank-dependent rounding guarantees for recovered power, with dimension-independent infimum 2/π. See [the statements, hypotheses and proofs](proof.md).

Use Python 3.12 and SymPy 1.14 for the following independent checks. They reproduce the corresponding JSON files in this folder.

```sh
python3 verify.py
python3 slab.py
python3 gap.py
python3 wide.py
```

The official participant verifier and its records are available through the project. With both unmodified files in the same local directory, one command checks the representative input and the other regenerates all 2,688 certificates, runs the official entry point on each and checks the representative bytes against the disk copy.

```sh
python3 -I /path/to/verifier/check.py submission
python3 registered.py /path/to/verifier
```

[Representative checker output](check_output.txt) · [Full cover scores and hash](registered-verification.json) · [Exact transition polynomials](slab-verification.json) · [Research log](log.md) · [Run trace](trace/verification.jsonl) · [Catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5024) · [Participant package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-005024)
