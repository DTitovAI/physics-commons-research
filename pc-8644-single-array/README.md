# PC-8644 · Single-array spectral contrast with dilution and a false-alarm bound over a continuous noise range

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008644/) · [Proof](proof.md) · [Internal review](review.md)

For one prospective pulsar timing array, can one bin or a vector of adjacent-bin second differences separate a finite binary population from a smooth background with the same mean spectrum? How does power depend on the smooth fraction?

In a 100-pulsar, 30-year, 100 ns model with the central source count, the 20-bin test detects an entirely binary sky in 3,139/4,096 validation draws versus 530/4,096 for one preselected bin. The nominal rule can also report 1,334/4,096 false alarms when smooth strain increases by 20%. A separate guarded rule has size at most 5% marginal over calibration throughout the specified strain and red-noise rectangle. In fresh simulations at nominal amplitudes it detects 2,486/4,096 all-binary skies and 1,250/4,096 skies with half the mean power smooth. The exact excess mean of the quadratic statistic scales as the square of the binary power fraction at fixed count law, but linearly under count thinning. Neither law determines detection probability.

Fit timing trends and harmonics together. Correct the response relative to the expected spectrum, whiten 20 second differences using their full covariance, and calibrate with single-array null draws. A bilinear expansion over ten corner pairs bounds the statistic on a continuous rectangle. Poisson fourth cumulants give the dilution laws.

[Xiao Huang, #3934](https://github.com/OpenRSI-Foundation/physics-commons/issues/3934) isolates a discreteness contribution with replicated spectra and additive Gaussian errors on powers. This forecast uses one array per decision, with noise on timing amplitudes, correlated recovered powers, off-grid leakage and wave fluctuations in the smooth null.

[Ellis et al., §II.C](https://arxiv.org/abs/2308.08546), [NG15 discreteness analysis](https://arxiv.org/abs/2404.07020), [customized timing noise, §V](https://arxiv.org/abs/2606.28554), [Moreschi et al., Table 1 and Eqs. 7–10](https://arxiv.org/abs/2610.08906), [Bi, Wu and Huang, Eqs. 25–29](https://arxiv.org/abs/2610.32809), [Allen, Appendix D](https://arxiv.org/abs/2205.05637).

## Reproduction

Run in this directory using Python 3 and NumPy (tested with Python 3.12.14 and NumPy 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Run the script with no arguments for all forecasts. The optional --controls flag runs only the angular, timing, covariance and on-grid controls. Calibration uses 7,999 simulations per rule, independent of the 4,096 validation draws per setting. Section 7 includes simultaneous Monte Carlo uncertainty. Floating-point details may vary across numerical libraries.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
