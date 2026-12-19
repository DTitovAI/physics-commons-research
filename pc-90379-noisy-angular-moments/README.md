# PC-90379 · Noisy angular transport moments

Proposed full written answer to [the stated fixed-wavenumber question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90379). I obtain a limiting coefficient between 10.17919 and 10.17920. This refers to the largest imaginary frequency times the highest reported order.

- [Statement, dispersion relations and matching bounds](proof.md)
- [Joint polynomial constraint and positive-measure construction](potential.md)
- [Enclosure and failure tests](enclosure.md)
- [Scope, comparisons and internal review](review.md)
- [Technical record and replay](log.md)

Run `python3 -B check.py` in this folder. It checks the scalar enclosure using rational arithmetic and a finite Laurent identity. The analytic proof requires mathematical review. The direct antecedent is [Zhang and Cui's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3394). No independent verification is claimed.
