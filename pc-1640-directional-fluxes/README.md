# PC‑1640 · Stationary spectra and both directional fluxes in a guide field

Denis Titov, Independent researcher (DTitovAI) · 12 December 2026 · With OpenAI Codex

**Written partial result for expert review.** The papers give a constructive answer in a restricted stationary MHD family for the [directional spectrum and flux question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1640). The guide field is oblique to the plane of the interacting modes. A transfer step can change both coordinate magnitudes. The output is the joint spectral measure and two cumulative transfer rates for prescribed drives. The transverse shear does not receive nonlinear feedback from the transported waves. Stability and universality for fully developed turbulence are open.

### Main results

1. [The scalar construction](proof.md) gives the finite-viscosity stationary covariance and the scaled law. A sinuous shear mixes each impulse. Integrating the dissipation over the ages of all impulses gives the cumulative profile. The late-age mass equals the surviving energy.
2. [The finite certificate](certificate.md) controls the infinite-system error from a finite integer matrix, including both adjacent exterior modes. For one fixed input and cutoff 8 the transfer fractions are about 0.475 along the field and 0.731 across it. Their masks overlap.
3. [The coupled paper](coupled.md) drives both Elsasser fields with unequal viscosity and magnetic diffusivity. It estimates the opposite-field correction, gives a sector density after orientation averaging and proves a uniform absolute flux error of order $\nu^{1/9}$. [The frequency comparison](profile.md) is part of that argument.
4. [Smooth driving pulses](colored.md) replace white forcing by compactly correlated temporal driving. A three-part pulse suppresses the critical-phase contribution and removes a logarithmic factor in the low-cutoff correction. The comparison takes viscosity to zero before sending the scaled cutoff to zero.

### Reproduction

For the integer residuals only, run with the standard library and assertions enabled.

    python3 -I -B certify.py --verify

The trial matrices are [s=8](matrix-8.json), [s=16](matrix-16.json), and [s=32](matrix-32.json). The verifier reports upward bounds on the residual and outward-rounded interval endpoints in [certificate.txt](certificate.txt). Running without the flag regenerates trial matrices and needs NumPy.

Other finite numerical controls use Python 3 with NumPy.

    python3 -I -B check.py
    python3 -I -B coupled_check.py
    python3 -I -B pulse_check.py

See [stationary.txt](stationary.txt), [coupled.txt](coupled.txt) and [pulse.txt](pulse.txt). Floating-point runs are consistency tests only. [Bounds.lean](Bounds.lean) contains auxiliary real algebra, checked via lake env lean from a configured Mathlib checkout with versions in [lean-check.json](lean-check.json). There is no formal verification of the PDE or scaling limit.

### Sources and provenance

[Alexakis and Biferale](https://arxiv.org/abs/1808.06186) survey cascade directions. [Alexakis, Bigot and Politano](https://arxiv.org/abs/0708.0765) discuss anisotropic MHD fluxes. [Bedrossian and Coti Zelati](https://arxiv.org/abs/1510.08098) study enhanced dissipation for shears. See also [passive-scalar invariant measures](https://arxiv.org/abs/1505.07356) and [the Batchelor spectrum at fixed Reynolds number](https://arxiv.org/abs/1911.11014). These motivate the problem and comparisons. We do not claim priority for shear enhancement, linear phase mixing, the cubic damping scale, the covariance equation or the use of spectral filters. The specific profile, its uniform comparison and the temporal filter effect for the driven two-field family are proposed for evaluation.

[Verification status](check_output.txt) · [Research log](log.md) · [Selected verification calls](trace.jsonl)
