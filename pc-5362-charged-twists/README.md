# PC-5362 · A local twist for charge-transferring tails

Denis Titov · Independent researcher

[Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5362). **Partial result** for mathematical review.

For translation symmetry with a conserved on-site integer charge at nonintegral filling, a putative local gap gives a bounded Fourier multiplier for translated correlations. The obstruction includes the anomalous spin-rotation and translation action with half-odd-integral spin. It reaches arbitrary pair couplings for exponent at least 3/2, dyadically regular modulated pair couplings throughout the range above 1, and arbitrary bounded body order at 2. The assumptions on symmetry and filling are essential to this proof. General locality-preserving anomalous actions remain open.

* [Proof and two-site results](proof.md)
* [Tests on many-site interactions and the endpoint 2](slices.md)
* [Uniform separated-correlation lemma](uniform.md)
* [An obstruction to extending the estimate by spectral boundedness alone](limit.md)

For context, [Liu et al.](https://arxiv.org/abs/2405.14929) discuss the general anomaly obstruction and the faster-than-inverse-square pair regime. [Ma](https://arxiv.org/abs/2405.14949) distinguishes spin-spin exchange from interactions coupling singlets. [Zhou and Li](https://arxiv.org/abs/2406.08948) study the long-range twist threshold. Here the result concerns the infinite-chain local gap in a prescribed invariant state. The proof retains a signed correlation factor for terms that transfer charge. It does not infer a finite-size gap rate for arbitrary rings.

The card has no official checking program. Run `python3 -B check.py` with assertions enabled in this directory. [Finite checks](checks.txt) probe signs, normalization, inactive gaps and the limits of the spectral bound. The infinite-chain argument is analytic and needs independent review. See [development notes](log.md) and the [technical selection](trace.jsonl).
