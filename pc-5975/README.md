# PC-5975 · An explicit AMP gap over cutoff DQI on transposed Gallager XOR for every fixed even k at least four

For transposed Gallager MAX-k-XORSAT, fix even k ≥ 4 and let size tend to infinity before degree d = kλ tends to infinity. I give a finite-step node AMP whose limiting √d times the expected correlation (twice the satisfied fraction minus one) exceeds 2.1, whereas standard phase DQI with ℓ/m ≤ 1/d has this coefficient at most 2 for every size. At k = 4, a 64-step grid gives a rigorously enclosed limiting coefficient above 2.114014, without optimizing a Parisi functional.

This addresses the Gallager part at high density. It gives a strict comparison on that ensemble using an explicit Gaussian sign process and a proof of the node correction. The labels enter DQI through the usual single phase on errors up to the cutoff, with arbitrary label-independent processing thereafter and no conditioning on rare successes. The separate Poisson inverse-Lipschitz case without that cutoff is outside the claim. The bound is asymptotic in degree, with no specified minimum finite degree.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer. The script checks finite-grid bounds with rational arithmetic, tests a small Walsh transform family and verifies gauge covariance of the node algorithm. The all-arity bound and convergence argument are analytic. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Decoded Quantum Interferometry Requires Structure](https://arxiv.org/abs/2509.14509), `III and `IV.A, for the phase model, cutoff and Gallager comparison.
- [Optimization by Decoded Quantum Interferometry](https://arxiv.org/abs/2408.08292), especially Theorem 10.1, for the mean-score context.
- [Local algorithms and the failure of log-depth quantum advantage on sparse random CSPs](https://arxiv.org/abs/2310.01563) for high-density message passing. See also [the conference version](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2026.78).
- [No Exponential Quantum Advantage for Decoded Quantum Interferometry with Local Quantum Decoders](https://arxiv.org/abs/2611.12718) for related comparisons under different assumptions.
