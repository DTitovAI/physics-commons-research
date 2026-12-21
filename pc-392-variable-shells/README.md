# PC-392 · Two obstructions to overlap for different radial laws

Denis Titov · Independent researcher · [Public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-392)

Read the [written proof](submission/proof.md) and the [scope and internal checks](review.md). The claim is partial. The paper allows different laws about different preparations. Either a finite response span or the stated integrable bound rules out a pair. No exclusion for unrestricted laws and responses is inferred.

## Reproduce the checks

Run `python3 -B check.py` from this directory, using Python 3.9 or later. No external package is required. The expected output is in [checks.txt](checks.txt). The script uses rational arithmetic. Use `shasum -a 256 -c SHA256SUMS` to check the eight files covered by the manifest.

The [official output](check_output.txt) is the response of the benchmark wrapper to this written submission. It requires a Lean file and did not assess the mathematics. [Development notes](log.md) and the [technical record](trace.jsonl) document selected steps in UTC. The latter contains one JSON object per line with intermediate material. Earlier file snapshots can be incomplete. The authoritative claim is in submission/proof.md.
