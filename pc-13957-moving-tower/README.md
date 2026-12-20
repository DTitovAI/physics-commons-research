# Local memory in a moving scar tower

Denis Titov · Independent researcher · [PC-13957](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13957)

Proposed answer to the existence question under local eigenstate thermality and nonzero coupling. The model has an exact replacement tower. The explicit matrix element into a thermal state can tend to zero. No claim is made for generic perturbations.

Read [the argument](proof.md) and [scope, sources and attempted falsifications](review.md). [Work log](log.md) and [selected technical record](trace.jsonl) describe the process. The record contains earlier drafts and deliberate negative tests. The files in this directory are the final versions.

## Reproduce

From this directory, run `python3 -B check.py` with Python 3.9 or newer, no extra packages and assertions enabled. Compare with [the saved run](checks.txt). Verify the files with `shasum -a 256 -c SHA256SUMS`.

The script enumerates the length-12 computational basis, eliminates the leakage constraints over the rationals and constructs the thermal witness directly. It checks phase conjugation, the orbit derivative and the local commutator in double precision. Changing the length is unnecessary. The checks are internal diagnostics. The mathematical argument requires expert review.
