# PC-90990 · Earthquake magnitude clustering at successive cutoffs

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90990) · [Work log](log.md)

Full answer to the stated existence question, previously answered by [#9589](https://github.com/OpenRSI-Foundation/physics-commons/issues/9589). The extension gives five strict alternating signs with the coupling fixed before the small-epsilon limit, and explicit cutoff scales.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The program verifies polynomial margins, tests the limiting algebra at 2,401 rational pairs, and checks the affine identity (13) at 54 parameter choices. The probability limits are analytical. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
