# PC-91332 · The cost of too few settings in two-qubit tomography

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91332) · [Work log](log.md)

Full answer to the exact question using [#13486](https://github.com/OpenRSI-Foundation/physics-commons/issues/13486). The additional theorem gives sharp error budgets below the exact threshold. The projective upper bounds use product measurements, and the lower bounds allow arbitrary entangled bases.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The program verifies the known upper witness and all five new arrays, including singles, pair targets and the shared-sign calculation. For the original exclusion run the verifier linked in reference 2 of the proof, which requires a C++ compiler. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
