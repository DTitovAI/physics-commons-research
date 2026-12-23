# PC-14511 · A temperature observable in the combined LISA spectrum and a four-year indistinguishability bound

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014511/) · [Proof](proof.md) · [Internal review](review.md)

Whole question about which combinations are constrained by resolved amplitudes, breaks and spectral shape in the stated fluid templates. We give a finite-data compatibility test for specified shape, foreground and noise uncertainty sets. A universal percentage forecast is undefined without these inputs.

On an ideal open band above the duration join, the logarithmic model of Caprini et al. exposes the redshifted expansion scale as a subleading coefficient of the sum, even with free efficiency, duration and binary amplitudes under the stated shape assumptions. A plateau-only band leaves a product degeneracy, and a feature map plus a joint data-space test gives the constraints when information is lost. For a compensated example at 100 and 69.44 GeV the optimal equal-prior error exceeds 49.38 percent even with three noiseless independent complex Gaussian channels in all positive Fourier bins through 0.5 Hz over four Julian years.

Compare analytic branches of the acoustic, turbulent and binary sum. Derive the finite-frequency ratio, spectral error thresholds, nuisance projection and a rational upper bound on relative entropy between the two complete spectral experiments.

[QingyunQian, submission 3932](https://github.com/OpenRSI-Foundation/physics-commons/issues/3932) establishes the short-duration broken-power feature symmetry. We analyze the separate piecewise logarithmic prescription before smoothing, prove extraction from the unresolved sum and bound distinguishability, including a certified two-point test.

[Caprini et al.](https://arxiv.org/abs/2403.03723) · [Phase-transition survey](https://arxiv.org/abs/2602.02861) · [Biekötter, Dashko and Radchenko](https://arxiv.org/abs/2611.25036)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script verifies both acoustic branches, the compensated spectra, low-branch ambiguity, a noisy-direction projection and the analytic Jacobian. It certifies the four-year bound with rational panel arithmetic.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
