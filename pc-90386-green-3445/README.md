# PC-90386 · Designing paired measurements under loss

**Corrected version.** [What changed and why](correction.md) · [Selected verification runs in UTC](validation.jsonl) · [File hashes](SHA256SUMS). The record contains the final reruns with outputs only. The original development records remain at the earlier links.

Partial written answer to [the paired rheometry problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90386). The proposed guarantee is 0.67545 for the original unrestricted design problem, against every permissible loss. The remaining width is 0.00269. The smaller widths in the paper concern explicitly restricted optimizations.

- [Design, proof and input from the original problem note](proof.md)
- [Transport for arbitrary surviving halves](compression.md)
- [Continuum coverage, dual bounds and the two-extreme-halves test](certificate.md)
- [Scope and internal review](review.md)
- [Technical record and replay](https://github.com/DTitovAI/physics-commons-research/blob/aaa0d7a4bc07f4f1f3d1784c9c9dc475ad151407/pc-90386-robust-rheometry/log.md)

Run `python3 -B check.py` in this folder. Rational inequalities and the analytic interpolation estimates are both needed. The work uses [Zhang and Cui's continuum reduction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3379). Independent checks of that input and of the additional arguments are requested.
