# PC-91556 · Lattice wave-packet participation at one observation time

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91556) · [Work log](log.md)

The fixed-time limit was established in [#15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915). The additional necessity theorem forces the peak to approach an endpoint at exponent one and determines the long branch and the low Fourier coefficients. It concerns the revised question in [#13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960).

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script checks the scalar interference inequality on a rational grid and the normalization in the localized inequality. It tests reflection and inverse branches numerically at four finite ranges. These walks are diagnostics only. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
