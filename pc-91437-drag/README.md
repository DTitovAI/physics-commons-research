# PC-91437 · Depth of the second glacier drag dip

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91437) · [Work log](log.md)

Starting with the model in [#14177](https://github.com/OpenRSI-Foundation/physics-commons/issues/14177) and the construction in [#15365](https://github.com/OpenRSI-Foundation/physics-commons/issues/15365), the proof finds the largest fall over both inverse speeds in a widening interval. It supplies five strict comparisons even in a regime where every fixed positive offset in the earlier scaling gives a rise asymptotically. The explicit example of [#14705](https://github.com/OpenRSI-Foundation/physics-commons/issues/14705) is separate.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script checks the slope algebra and evaluates the two-line formula with 95-digit decimal arithmetic. It does not compute the exact circle pressure. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
