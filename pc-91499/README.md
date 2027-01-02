# PC-91499 · Sharp doublet penalty and a higher multiplicity gap for collapsing Halbach cuts

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The proof establishes a sharp doublet bound beyond vanishing phase defect. Larger fixed groups admit a strict comparison using three Fourier rows. Read Sections 2 and 3 for the cluster projection, Section 4 for the scalar certificate, and Section 5 for the attaining design.

## Reproduction

Run `python3 -B check.py` from this directory with assertions enabled, using Python 3.9 or newer. Only the standard library is needed. Integer intervals verify the signs bracketing the stationary point, the coefficient and norm enclosures, and the three-row lower bound. Analytic arguments in the proof control the whole circle and the asymptotic limit.

## Scope and provenance

Spacing can drift across long distances. The attaining pairs have nonvanishing local phase defect. The argument does not cover arbitrary cut patterns, and it does not settle the unrestricted coefficient.

[Zhang and Cui, problem proposal #14435](https://github.com/OpenRSI-Foundation/physics-commons/issues/14435) · [Original note](https://github.com/DelicateNorman/segmented-dipole-field/blob/03f56040ac1e33d91427921ef5cf4d97f5bffc15/proof.md) · [Xie, #15300](https://github.com/zqxie77/physics-commons/blob/0872291187b2cbcd11d75574accb3410dde6b58e/solutions/zqxie77/PC-91499/submission/proof.md) · [Ma, #15496](https://github.com/JRMark-Lab/openphysics/blob/cf9303fcc7d88184cb19acb5d8e29cbf5b7b53e1/PC-91499/proof.md) · [sultan11th, #15990](https://github.com/sultan11th/physics-commons-research/blob/796115912ce902910baba3c37256090921d62820/pc-91499/proof.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
