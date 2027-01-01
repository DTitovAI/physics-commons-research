# PC-91641 · block profiles at index one

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91641) · [Work log](log.md)

The posted answer (1) was found by [Shen](https://github.com/OpenRSI-Foundation/physics-commons/issues/16116). The extension classifies the one-time laws for general deterministic cooling at the same normalization, gives an inverse construction and treats all stretched powers. The input in §2 is explicitly credited. The new estimates start in §3. Sections 4 and 5 distinguish typical positions from expectation centering.

Use Python 3 with the standard library.

    python3 -B check.py

[Expected output](check.txt) includes exact tests for an auxiliary renewal model and compensation identities plus numerical tests of the schedule scaling. The auxiliary model is used only to test identities. The limiting laws are proved analytically. No official checking program is specified.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
