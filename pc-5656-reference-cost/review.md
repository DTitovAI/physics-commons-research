# Scope and internal checks for PC-5656

## What the construction answers

The [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5656) asks for phase-sensitive readout, an informationally complete measurement on specified modes and quantitative dependence on flux, loss and noise. Section 1 of the [proof](submission/proof.md) specifies the modes and one outcome per preparation. Sections 2–3 give the reconstruction, a necessary and sufficient condition on the received reference, and a loss and calibration bound. Sections 4–5 give matching statistical orders and separate a weak signal from a weak reference. Section 6 gives physical limitations. A single outcome need not determine a phase or even include a photon.

The assumed receiver allows interference of any chosen modes and photon counting, with the same known signal efficiency in each mode. The low-reference-flux results fix the number of modes, photon cutoff and positive efficiency. Their constants need not be small. The optimized reference is allowed a higher peak intensity. Its realized component is hidden from the estimator. The reference phase error acts independently on each preparation and its Fourier coefficients are calibrated. The lower bounds allow adaptive processing but retain the per-shot total-number restriction. They do not rule out coherent measurements combining several preparations.

## Attempts to falsify the claim

1. A diagonal reference erases all off-diagonal differences between signal number sectors even at high intensity. Loss of a single required difference already gives indistinguishable opposite superpositions. Within a fixed signal number sector multiple modes still interfere. The proof of sufficiency explicitly reconstructs those entries too.
2. Reversing the representation indices in the trace estimator can conjugate the inferred coherence. A one-photon test with imaginary signal coherence and the four Pauli settings checks the sign. The program also checks two-port Haar orthogonality through sector 13 using exact rational integrals. The proof for more ports uses irreducibility on every symmetric power.
3. The loss inverse is a linear inverse on the cutoff. It need not be a physical channel. The program checks 1,323 matrix-unit inversions on two signal modes at three efficiencies. Equation (5) separates physical-state projection from the inversion and retains the loss dependence.
4. Merely dividing by a small reference coherence gives a poor variance estimate for intermittent illumination. The count $N+1$ is impossible on the vacuum component. Thus its probability is at most $F$ even though the squared divisor is of order $F^2$ for fixed visibility. The numerical table reports the variance factors for the vacuum to two-photon coherence, before representation dimension factors. Background counts or population beyond the cutoff can spoil this argument.
5. In 540 parameter combinations the program checks the two-dimensional fidelity identity, truncated sums and tail bounds. The analytic bound uses the full tail. The lower bound continues to hold with classical adaptation because the affinity bound is conditional on each history. Estimating the vacuum without any data is competitive if the target accuracy is held fixed as signal brightness tends to zero. Equation (7) uses a shrinking target to address this issue.

## Comparison and attribution

My [#335](https://github.com/OpenRSI-Foundation/physics-commons/issues/335) already claimed a full solution with a binary detector and random displacements. Its [proof](https://github.com/DTitovAI/physics-commons-research/tree/b4e5c3007acd72ee78a84dced4b1a8d34d9f6ae4/pc-5656) has its own model assumptions. This separate contribution addresses a different calibrated receiver. It adds a quantum-reference criterion, matching upper and lower shot costs for identical and optimized illumination and the weak-signal regime. A smaller exponent under the same mean budget does not imply an improvement at the same peak power or with a binary detector.

Relevant context from a targeted title and abstract search follows. No claim is made to priority for phase averaging or fixed-number tomography.

* [Quantum reference frames](https://arxiv.org/abs/quant-ph/0610030) and [modes of asymmetry](https://arxiv.org/abs/1312.0680) give background on phase restrictions. [Multiphoton tomography](https://arxiv.org/abs/1806.02436) concerns reconstruction with linear optics and counting. [Overlap tomography](https://arxiv.org/abs/1708.08463) is relevant to the earlier detector.
* [Quantum attosecond pulses](https://arxiv.org/abs/2502.09427), [FEL characterization](https://arxiv.org/abs/2608.00153) and [squeezed-vacuum interferometry](https://arxiv.org/abs/2610.30005) give physical context. A calibrated optical setup meeting the present idealized assumptions still requires experimental validation.

Independent review of the reference budget and the two statistical lower bounds would be useful. These finite checks do not certify an infinite family or establish global priority.
