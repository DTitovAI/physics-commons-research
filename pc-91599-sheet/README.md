# PC-91599 · Force relaxation near a cancelled wrinkle mode

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91599) · [Work log](log.md)

The fixed-profile exclusion is due to [#15973](https://github.com/OpenRSI-Foundation/physics-commons/issues/15973). The new results describe passage between the two limits, the first logarithmic correction and the sharp extremal corrections for compact families with a sign-changing path as specified in the theorem. A profile optimized at each observation time may fall below the ordinary limit even though fixed ordinary profiles eventually approach it from above.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script tests the dispersion identity and the Gaussian moment calculation on rational input, including the two poles. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
