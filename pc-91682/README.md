# PC-91682 · A finite bulk-stiffness threshold for disk optimality via an active-area Stokes inequality

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

For sufficiently large finite stiffness the disk minimizes the first eigenvalue among all bounded open planar sets of area π. The proof also gives the sharp area inequality for divergence-free fields in the plane.

## Reproduction

Run `python3 -B check.py` in this folder with assertions enabled. The standard-library program checks sample Bessel identities, a translated mode, annuli with inactive centers and two-sided strip masks. Small floating-point differences are expected. No threshold is computed.

## Scope and provenance

The proposed proof is existential. I do not give the smallest threshold. The key checks are the restricted distribution function in §1, the two flux cancellations in §2, compactness under splitting in §4 and the squared trace cost for rough sets in §5. The tests include the translation mode, where omitting this cost gives the wrong sign. This is a proposed solution awaiting review.

[Xiaotian Li, problem proposal #17950](https://github.com/OpenRSI-Foundation/physics-commons/issues/17950) · [Henrot, Lemenant and Privat, Minimization of the first eigenvalue for the Lamé system](https://arxiv.org/abs/2412.06437) · [Henrot, Mazari-Fouquer and Privat](https://arxiv.org/abs/2401.09801) · [Tang and Zhang, §7](https://hexagonmath.org/pdf/2612.02392v1#page=17) · [De Philippis, Hirsch and Nahon](https://arxiv.org/abs/2609.12180)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
