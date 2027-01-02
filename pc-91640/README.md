# PC-91640 · Singular Rényi minima under finite tensor products with varying supports and flat directions

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

See the theorem in §1 and the examples in §5. Scalar compression means that in singular bases every supported top block is a scalar multiple of the base identity block.

## Reproduction

Run python3 -B check.py in this directory with assertions enabled. Tested with Python 3.12 and NumPy 2.5.5. The 1,080 joint tests and 3,960 slices, including adjoint checks, illustrate the formulas from the proof. They do not certify a universal inequality.

## Scope and provenance

Equal nonzero singular values are required in each factor. The proof does not cover general nonscalar support compression or all rational orders without splitting. The general local additivity question remains open here.

[Xiaotian Li, problem proposal #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993) · [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) · [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) · [#16577](https://github.com/OpenRSI-Foundation/physics-commons/issues/16577) · [#17800](https://github.com/OpenRSI-Foundation/physics-commons/issues/17800) · [Yang and Gour](https://arxiv.org/abs/2612.06433)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
