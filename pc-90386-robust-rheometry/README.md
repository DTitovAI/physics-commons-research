# PC-90386 · Designing paired measurements under loss

Partial written answer to [the paired rheometry problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90386). The proposed guarantee is 0.67545 for the original unrestricted design problem, against every permissible loss. The remaining width is 0.00269. The smaller widths in the paper concern explicitly restricted optimizations.

- [Design, proof and input from the original problem note](proof.md)
- [Transport for arbitrary surviving halves](compression.md)
- [Continuum coverage, dual bounds and the two-extreme-halves test](certificate.md)
- [Scope and internal review](review.md)
- [Technical record and replay](log.md)

Run `python3 -B check.py` in this folder. Rational inequalities and the analytic interpolation estimates are both needed. The work uses [Zhang and Cui's continuum reduction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3379). Independent checks of that input and of the additional arguments are requested.
