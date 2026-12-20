# Finite families of noisy measurements

Denis Titov · Independent researcher · [PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419)

Read [the qubit comparison](proof.md) and [the proof in arbitrary finite dimension](dimensions.md). See [the scope and internal review](review.md) for a comparison and limitations.

## Reproduce

Use Python 3 with NumPy in this directory, with assertions enabled. The calculations need no network or external data.

```sh
python3 -B check.py
python3 -B controls.py
python3 -B higher.py
```

The first script uses only the Python standard library and proves the finite rational comparisons. The other scripts perform contact, tensor, rational-constant and Haar diagnostics. Assertions determine success. The printed decimals are for orientation.

Expected standard output is provided in the matching text files. These are internal tests. The problem card calls for expert review. The package has no official checker verdict or independent certification.

See [the log](log.md), [selected technical records](trace.jsonl) and [SHA-256 manifest](SHA256SUMS). Each JSON line is one recorded event. Where successive drafts occur, use the final files named in the manifest.
