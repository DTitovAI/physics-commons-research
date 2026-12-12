# Research log · 12 December 2026

* Read PC‑1640, the expert verification route and the cited cascade survey. Looked for prior submissions and related papers on MHD fluxes, enhanced shear dissipation and forced passive scalars.
* Constructed a homogeneous solution with an oblique guide field and a vertical carrier. Derived stationary covariance, spectral masks, input normalization and a weak limit of the dissipation distribution over all ages.
* Replaced an initial attempt at stationary matrix evaluation with a Cayley iteration. Checked the stationary balance at four scales. Added a separate integer residual certificate for selected one-way fluxes, including the uncomputed exterior coupling. Input matrices are public data of this calculation.
* Extended to two incident fields with a general positive finite ratio of diffusivities. Removed the fast phase and added an opposite-field derivative correction. Used the integrated discrepancy and remaining energy, as in earlier evolution estimates, plus a windowed Fourier comparison for threshold errors.
* Tested the coupled equations directly by integrating in time for three nonzero sign and cross-diffusion combinations and a zero-coupling control. Repeated one resolution with half the time step. The test duration is finite.
* Derived the smooth-pulse formula, averaged the phase both directly and in Fourier modes, and checked the two different successive-limit corrections. The fixed forcing acts only on wave numbers of length one.
* Checked elementary coefficient and quadratic identities in Lean. The attached verification record contains selected reproducible controls. No independent review of the complete mathematical proof is claimed.
