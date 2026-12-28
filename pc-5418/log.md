# Development and internal checks

28 December 2026 UTC. Selected milestones, with times of the corresponding records in trace.jsonl.

- 18:10. Catalog snapshot. The target uses simultaneous jets on two grids. Compared the statement with Open Problem 7.1 and the simple-node baseline listed in the [proof](proof.md).
- 18:14. Periodizing two moments isolated the two interior translates for double zeros. The weighted first-power argument loses its strictness at dimension eight. It survives as the sample defect estimate.
- 18:17. Tested the squared-radius profile with its polar Jacobian. Both endpoint conditions imply a periodic mean-zero derivative.
- 18:24. The Gaussian phase and Plancherel put the sharp cell frequency at the inversion threshold. The equality case can be handled without a strict bound by matching the second derivative. The angular extension uses the dimension shift.
- 18:27–18:28. An attempted change of radial weight below eight did not supply positivity. Recorded the proof and checked the algebra and the Gaussian test family. Only the identities in the proof are used for the theorem.

## Checks against failure

1. A nonzero first sine in one cell saturates the local inequality. Gluing different amplitudes would invalidate second-derivative continuity. Even without an origin value prescribed, the Jacobian contributes at least the third power of the squared radius.
2. The $t$ variable has a factor of $\pi$ in the phase. The period-one Fourier coefficients therefore sample $2n$. The exterior Jacobian is $|x|^{-2}$. Dropping it changes the threshold. Direct paired integration on Gaussian examples checks this independently of the Laurent exponent test.
3. A value bound on every sphere without the derivative would lose the periodic endpoint condition. In the general angular argument multiplication by $r^{-\ell}$ is used only at positive nodes. Smooth extension at zero comes from orthogonality.
4. Higher order also changes the spacing, so retaining two derivatives of data cannot be used to assert the same conclusion at spacing three. A concrete sign obstruction for the trial multiplier is in §6.

These are internal checks. No independent assessment of priority or correctness is asserted.
