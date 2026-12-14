# Sources, priority and checks

## Formulation and comparison

* The [Problem 39 card](https://openrsi.foundation/openrsi-physics/#task-couette-global-stability) asks for a positive global stability certificate. The target at 400 and the published reference at 252.4 concern stability. The exclusions in this manuscript concern a sufficient proof procedure. These are different quantities.
* [Fuentes, Goluskin and Chernyshenko, Physical Review Letters 128, 204502](https://arxiv.org/abs/1911.09079) develop polynomial Lyapunov functions with a resolved part and an unresolved energy. [Darrow, Carlson and Goluskin](https://arxiv.org/abs/2606.18232) develop related quartic estimates. A different handling of simultaneous unresolved forces may escape the present hypotheses.
* [Benedict Irwin, submission 171](https://github.com/OpenRSI-Foundation/physics-commons/issues/171), reports a checker certificate at 362. His [stationarity construction and spectral argument](https://github.com/BenedictIrwin/openphysics-couette-stability/blob/7265e33998f3218d916da64cdb35d3b6a1ebb091/obstruction/README.md) are essential prior work for the negative result. The 40-amplitude count, integer scan, continuous range beginning at 1038, forcing relaxation, and use of the 41st real eigenvalue are credited to that source. Irwin also uses clamped Legendre functions and verified symmetric elimination. His separate integer calculation includes values below our continuous cutoff.
* [Bo Chen, submission 874](https://github.com/OpenRSI-Foundation/physics-commons/issues/874), reports a certificate at 326. His [description of the projected estimate](https://github.com/bochencs/opb-p39-couette-l3/blob/4afa6d054a82d5ea7fad0ffd06841e7b03f343fb/Proof.md) gives the energy normalization, strain and projected Gram bounds and the role of the residual allowance.

The proposed additions are the projection lemma, the wall-sensitive estimate for the second harmonic, the continuous exclusion from 500.89 and the two-shear converse through 500.88 for criterion (C). The publicly described mathematical relaxation is the subject of the theorem. We have neither run the official checker on an obstruction nor assumed it certifies negative results. No proof of novelty or independent assessment of this manuscript is claimed.

## Reproduction

The standard-library calculation [verify.py](verify.py) encloses the two endpoints and the high-frequency remainder. The optional NumPy calculation [crosscheck.py](crosscheck.py) takes the trial vector from the manuscript, uses a different clamped Chebyshev basis, checks two resolutions and compares 120 direct physical-grid convection integrals to the simplified expression. The last calculation is a floating-point diagnostic. At the lower endpoint the leading penalized value in this test was approximately $-1.246\times10^{-6}$.

[Projection.lean](Projection.lean) checks seven auxiliary lemmas concerning the surplus, force budget, stationary identity, high-mode square, two-shear implication and two numerical inequalities. Function-space arguments, Fourier reductions and the interval code require separate review.
