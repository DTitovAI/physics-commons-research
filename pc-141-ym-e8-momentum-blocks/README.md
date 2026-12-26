# YM-E8 · Momentum sector comparison and the energy of a plaquette transition

Denis Titov · Independent researcher · [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · Partial result

[Proof](proof.md) · [Scope checks](review.md) · [Research record](log.md) · [Check output](checks.txt)

**Part I is a finite Wilson theorem.** It builds on the scalar comparison of [Yu and Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762). It bounds each padded momentum block of a microscopic scaled patch, obtains a spectral window law shifted by the input energy, and gives a growing lower bound on output momentum participation for each individual input in the specified band. The distances in that law shrink in physical units on the logarithmic trajectory.

**Part II concerns general transfers.** It tests the effect of ambiguity in choosing a nearly maximizing direction. The marked order needed to decide collapse of that ambiguity is logarithmic in an effective rank in the worst case, counting occurrences per trace with arbitrary empty lengths. The lower bound concerns this robustness property, independently of the actual error on the simple vacuum.

The estimates do not control the complete renormalized hierarchy of YM-D15 or prove a positive mass gap. YM-E8 and PC-141 remain open.

Run `python3 -I -B check.py` with the Python 3 standard library. The finite algebra and numerical controls do not simulate a Wilson trajectory. The operator bounds and limits are proved analytically.
