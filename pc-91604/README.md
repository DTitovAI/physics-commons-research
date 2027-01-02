# PC-91604 · A curvature criterion across Morse levels and an NEC obstruction to smooth horizon distance

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Read Section 2 for the integrated identity across critical levels and Section 4 for the obstruction. The full NEC, including the mixed terms in the example, is addressed separately from the necessary averaged condition used in the estimate.

## Reproduction

Use `python3 -B check.py` with Python 3.9 or newer and compare to [check.txt](check.txt). No third-party modules are required. These exact arithmetic tests check local algebra and constants. The proof of the geometric conclusions is in [proof.md](proof.md).

## Scope and provenance

The obstruction concerns the smooth distance argument. It is not a counterexample to the mass bound. I have no proof that a suitable exhaustion exists in every exterior or that the argument covers degenerate horizons.

[Xiaotian Li, proposal #15761](https://github.com/OpenRSI-Foundation/physics-commons/issues/15761) · [Yang, Li and Cai](https://arxiv.org/abs/2205.08246) · [Borghini and Fogagnolo](https://arxiv.org/abs/2307.14618v1) · [Earlier proof by 曹皓玮](https://github.com/gitchw/physics-commons-contributions/blob/63bb6f46ac90230859282d11dbab7d607d14435f/pc91604/proof.md)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
