# PC-91266 · Sharp total-hopping cost near an ideal Chern band

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91266) · [Work log](log.md)

This develops [#12458](https://github.com/OpenRSI-Foundation/physics-commons/issues/12458). The requested limit has an effective value specification and a tighter enclosure than the lower bound of [#12395](https://github.com/OpenRSI-Foundation/physics-commons/issues/12395) and the trial of [#12458](https://github.com/OpenRSI-Foundation/physics-commons/issues/12458). The optimum requires signed profiles and cannot have compact support. The fixed reduction from the two-orbital problem is an explicit input.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script checks the trial integrals, variation ratio, Taylor bounds, and the conversion to a decimal enclosure with exact rational inequalities. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
