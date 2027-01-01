# PC-91381 · Sixteen product states on two qutrits and a ququart

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91381) · [Work log](log.md)

The exact negative answer is due to Huai-Ming Yu [#13861](https://github.com/OpenRSI-Foundation/physics-commons/issues/13861). The proof uses that finite graph obstruction to give a quantitative conclusion for nonzero coherence. A family with all local and complementary maximal minors nonzero explains the limitation.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script checks the rational inequalities and all 18,020 maximal minors of the example. Section 5 of the proof gives the separate source, hash and replay instructions for the finite graph computation. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
