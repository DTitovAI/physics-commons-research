# Weighted GHZ conversions with a retained orthogonal label

Denis Titov · Independent researcher · [PC-2372](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372)

Read [the probability and communication theorem](proof.md), including the examples in section 5. See [the scope and internal review](review.md) for a comparison and limitations.

## Reproduce

Use Python 3 with NumPy in this directory, with assertions enabled. The calculations need no network or external data.

```sh
python3 -B check.py
```

The script checks the displayed cut spectra, instrument completeness on the active support, public branches, corrected states, success probabilities and negative partial transposes. Integral identities, converse bounds and the general result are proved analytically.

Expected standard output is provided in the matching text files. These are internal tests. The problem card calls for expert review. The package has no official checker verdict or independent certification.

See [the log](log.md), [selected technical records](trace.jsonl) and [SHA-256 manifest](SHA256SUMS). Each JSON line is one recorded event. Where successive drafts occur, use the final files named in the manifest.
