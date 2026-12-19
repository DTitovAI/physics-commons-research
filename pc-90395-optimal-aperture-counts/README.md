# PC-90395 · Source counts at the optimal aperture

Partial answer to [the fixed-array asymptotic question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90395). For the count divided by the square of the order the lower limit is above 0.7176 and the upper limit is at most 0.75. Existence of a limit remains open.

- [Reduction, comparison and spherical consequence](proof.md)
- [Odd equations and rank costs](completion.md)
- [Polar interpolation estimate and constants](interpolation.md)
- [Scope and internal checks](review.md)
- [Technical log](log.md)

The acoustic reduction is from [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3409). Run `python3 -B check.py` here to check the rational enclosures and selected integer budgets. No installation is required. The analytic and topological arguments require separate mathematical review.
