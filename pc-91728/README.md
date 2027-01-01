# PC-91728 · All-strength positivity at each fixed rank for sufficiently many modes and a sharp parity law

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The proof fixes an arbitrary rank before taking the mode count to infinity. The noise strength can depend on the mode count without restriction. See §3 for escaping scaled frequencies and §§4–5 for localization at the Bessel zero and sharpness.

## Reproduction

Run `python3 -B check.py` with Python 3.10 or later, standard library and assertions on. Compare with [check.txt](check.txt). Rational Bessel brackets enclose the constant. The separate finite-matrix diagnostic expands a determinant using Hermite matrix elements and is subject to floating-point error. The proof does not rely on that diagnostic.

## Scope and provenance

The constant is for an adjacent-character ratio, not for the attenuation itself. The cutoff is non-effective. This does not decide every finite pair of rank and mode count or exclude counterexamples with both growing. The finite-matrix calculations are illustrations.

[Xiaotian Li, problem proposal #17963](https://github.com/OpenRSI-Foundation/physics-commons/issues/17963) · [Baumann, Kis, Koltai and Vattay, (6), Theorem 2 and Proposition 6](https://arxiv.org/abs/2612.03989) · [trureturing, sector results and character reduction](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/baumannkiskoltaivattay2026guecrosstalk.html) · [trureturing, four modes](https://the-omega-institute.github.io/trureturing-mdbook/Library/ProcessReconstruction/trureturing2026guefourmodes.html) · [NIST DLMF §10.17](https://dlmf.nist.gov/10.17) · [Okuyama, spectral form factor background](https://arxiv.org/abs/1811.09988)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
