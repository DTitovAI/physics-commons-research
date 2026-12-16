# PC-6707 · Volume and interaction occupancy in a fast flavor pulse

Denis Titov · Independent researcher

**Partial result for [PC-6707](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6707).** Does putting more particles in a larger box make their one-particle flavor evolution exactly factorized? In this spatially inhomogeneous three-dimensional moving-spin model with a crossing, the correction survives the box limit on every fixed window about nonlinear turnover. Its size can nevertheless decrease inversely with the number of particles in an interaction volume when that second parameter is changed.

* [Fixed-density proof](proof.md) specifies the kernel, angular data, normalizations and seed. The mean-field pulse turns at any prescribed fixed age $T>0$. At the turn the longitudinal polarization of the positive ring is $3/37$. This number is for the factorized pulse.
* [First response](response.md) proves the sharp order in the dense-packet comparison, including at the individual maxima for generic fixed ages. It supplies the coefficient by a linear one- and two-site system, with an error little-oh of the leading scale on bounded times.
* [Continuous angular spectra](angles.md) treat iid directions sampled at fixed density. For any crossing, a signed angular-bin calculation proves a nonzero volume-limit discrepancy on every positive-length fixed time interval. Smooth distributions concentrated about the reference directions also allow a proof of nonlinear turnover at high fixed occupancy for suitable fixed seeds.
* [Perturbations](robustness.md) allow small angular splitting into arbitrarily many nearby beams and small position-dependent rotations of the preparation. The spatial grid used to evaluate the prescribed kernel can be refined separately from the particle spacing.

For general broad spectra, the existence and location of nonlinear saturation are left open. The actual size of this effect in a given supernova is undetermined. The comparison is with factorized kinetics for **the same** Hamiltonian. This leaves open the selection of a physical wave-packet prescription, effects beyond forward scattering, the limit of vanishing seed with volume and long-time behavior. The positivity of a window norm does not furnish a large pointwise signal.

## Relation to existing work

* [Laraib and Richers](https://arxiv.org/abs/2507.02040) introduced the moving-spin calculation used as motivation. [Their two-beam study](https://arxiv.org/abs/2511.16506) examines resolution and boundary conditions. [Laraib et al.](https://arxiv.org/abs/2610.12334) study a circuit implementation and finite-system tests. The present comparison fixes a three-dimensional packet kernel and density throughout the volume limit.
* [Fiorillo and Raffelt](https://arxiv.org/abs/2601.15372) discuss the single-wave reduction and the two-beam mechanism. The unperturbed factorized solution here has an exact two-ring symmetry. The many-spin dynamics keeps different moving positions and velocities.
* [Paul and Pulvirenti](https://arxiv.org/abs/1710.03618) develop mean-field expansions in inverse total particle count. Here the small parameter is the inverse **local** count on a weighted moving graph. The argument is given directly with bounds uniform in the number of boxes.
* [Mezzacappa](https://arxiv.org/abs/2604.24970), Sec. 3.1, gives the supernova context. [Froustey et al.](https://arxiv.org/abs/2606.12404) illustrate the separate question of non-forward physics.

## Checks

Use Python 3.12 with NumPy 2.3.5. Run `python3 -I check.py` and `python3 -I stress.py` with assertions enabled. [Reference output](checks.txt) covers the exact Fourier coefficients, 360 streaming checks, an underresolved negative control and the angular cancellation in (12). The second script compares the repeated-bond formula and the response terms to explicit small spin matrices, and tests the angular instability. [Pulse.lean](Pulse.lean) checks polynomial identities from the pulse and repeated-bond calculation via `lake env lean Pulse.lean` with Lean 4.35.0 and Mathlib. [Lean run](lean-report.txt). These are auxiliary checks. The thermodynamic limit and the dense response require written review.

[Log](log.md) · [Selected technical record in UTC](trace.jsonl) · [Checksums](SHA256SUMS). The record contains selected searches, article identifiers, technical development notes, file writes and checks. It is a technical extract with local identifiers omitted.
