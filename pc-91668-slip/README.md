# PC-91668 · Time of growth at a diffusing slip surface

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91668) · [Work log](log.md)

The energy order and upper examples are due to Sebastian Drazsky [#17811](https://github.com/OpenRSI-Foundation/physics-commons/issues/17811). I derive a correction of order at least the five-thirds power of the logarithm to the earlier lower bound. Local pressure control gives the same lower law for maximum velocity, independently of width and tangential periods. The proof also separates two possible endpoint tests in the earlier question.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script checks exact polynomial envelope integrals and the deficit estimate at 113 scales. The analytic arguments and the upper example cited in §6 are separate from this check. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
