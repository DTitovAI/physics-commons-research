# Joint precision in a passive optical sensor

Denis Titov · Independent researcher · [PC-1086](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1086)

Read [the joint design theorem](proof.md), [the exact pulse test](pulses.md) and [the limiting law and two-site example](exceptional.md). See [the scope and internal review](review.md) for a comparison and limitations.

## Reproduce

Use Python 3 with NumPy in this directory, with assertions enabled. The calculations need no network or external data.

```sh
python3 -B check.py
python3 -B device.py
```

The first test reconstructs input designs from matrix moments and includes negative controls. The second works directly with a two-mode resolvent and verifies the slopes using rational arithmetic.

Expected standard output is provided in the matching text files. These are internal tests. The problem card calls for expert review. The package has no official checker verdict or independent certification.

See [the log](log.md), [selected technical records](trace.jsonl) and [SHA-256 manifest](SHA256SUMS). Each JSON line is one recorded event. Where successive drafts occur, use the final files named in the manifest.
