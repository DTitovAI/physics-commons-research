# PC-91689 · A uniform linear bound on Gaussian infidelity from the active entropy deficit

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

[PC-91689](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91689) asks for a single coefficient for the entire active range. Section 2 treats splitting even when position variance is lost in the limit. Section 3 proves the penalized minimum and rigidity by conditioning rotated copies. Section 4 proves stability using a lower Hessian estimate with a cutoff and two different compactness arguments at the endpoints.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or later and the standard library. Compare with [check.txt](check.txt). The script checks the Gaussian parameters and the oscillator lower bound with fractions, then integrates 84 entropy perturbations. The last discrepancy is a deliberate control that drops the kinetic term. The floating-point differences can vary slightly across platforms.

## Scope and provenance

The constant is existential. The local number 2 in the contradiction is not proposed as a global constant. The proof covers the pure one-mode problem. The finite checks illustrate the scaling, gap and sensitivity to the kinetic term. The infinite-dimensional and endpoint claims rest on the proof.

[Xiaotian Li, problem proposal #15762](https://github.com/OpenRSI-Foundation/physics-commons/issues/15762) · [Walborn and Cerf, Eq. (29) and Appendix B](https://arxiv.org/abs/2612.43831) · [Lian, Theorem 1.1](https://hexagonmath.org/pdf/2612.01035v1)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
