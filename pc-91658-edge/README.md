# PC-91658 · upper noise edge for adaptive equatorial measurements

[Proof](proof.md) · [Checks](check.py) · [Expected output](check.txt) · [Work log](log.md) · [Technical selection](trace.jsonl) · [Checksums](SHA256SUMS).

The answer to the universal question is no, as first shown in #17724 among the submissions considered here. This follow-up gives a matching asymptotic scale and constant for the supremum of the improving noise parameters. Section 5 also gives an explicit smaller sufficient size at unit noise parameter. Neither the exact threshold at each size nor a small experimental example is claimed.

Run `python3 check.py` with Python 3.9 or later and assertions enabled in this directory. No additional packages are needed. The script checks constants, branch identities at selected depths and parity examples. The analytic comparison for all policies and the asymptotic theorem require the proof. No external verdict is claimed.
