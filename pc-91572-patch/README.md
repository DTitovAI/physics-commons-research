# PC-91572 · Monomers and dimers on free honeycomb patches

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91572) · [Work log](log.md)

An analytic evaluation by a series, with a joint free-boundary expansion. The bulk method builds on [#15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854). A different expansion is in [#15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861). The orientation-dependent order-one term is strictly positive in the plus convention on even-by-odd rectangles.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The program verifies the six tree costs, compares stack words with exact transfer through order five, tests extra boxes and reproduces the five interval bounds at order fourteen. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
