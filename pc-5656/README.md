# PC-5656 · An exact criterion for optical tomography with correlated reference noise, including a zero-mean reference

For finitely many specified pulse modes, one click/no-click bit per shot and independently tunable coherent displacements, I prove a necessary and sufficient condition for informational completeness with positive efficiencies and calibrated random reference gains bounded above and away from zero, with correlated phase errors. For every required occupation difference $d$, the conditional harmonic $\mathbb E[e^{i d\cdot\Phi}\mid R]$ must be nonzero on a set of positive probability, even when the gains $R$ are unobserved on individual shots. This holds on the full multimode Fock space and on a total-number cutoff, where $D^2-1$ binary settings suffice for dimension $D$, and a three-setting qubit example works even with zero mean field and zero first phase harmonic.

A theoretical construction for the stated calibrated mode space. The detector is an established overlap measurement. The criterion addresses multiplicative reference noise and the proof gives flux, loss, calibration, truncation and sampling bounds. Each shot supplies a phase-sensitive outcome, with tomography over repeated preparations. The construction assumes independent preparations, a common phase origin and fixed, known noise statistics. It does not establish a stable infinite-dimensional inverse or demonstrate XUV hardware. Please check the Mellin argument in (4), the cutoff bound (5) and the correlated versus independent noise control (6).

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10+ and NumPy (tested with NumPy 2.3.5). The three exact rational moments, qubit inversions, two-mode design and two loss-of-information controls are tested. The sampling illustration uses ten million simulated shots per setting. Floating-point results, design pivots and random draws may vary with the library. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Tiedau et al., overlap tomography with one on/off detector](https://arxiv.org/abs/1708.08463).
- [Kiukas et al., informational completeness for covariant phase-space observables](https://arxiv.org/abs/1204.3188).
- [Azzolin et al., single-shot FEL pulse characterization](https://arxiv.org/abs/2608.00153), [Even Tzur et al., quantum attosecond pulses](https://arxiv.org/abs/2502.09427) and [Ma et al., bright squeezed vacuum interferometry](https://arxiv.org/abs/2610.30005).
- [Related discussion on coherent vector fields, PC-431](https://github.com/OpenRSI-Foundation/physics-commons/issues/116).
