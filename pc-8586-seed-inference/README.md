# PC-8586 · Sharp seed-fraction inference with uncertain growth, noisy selection and a window-dependent minimax exponent

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008586/) · [Proof](proof.md) · [Internal review](review.md)

Whole identifiability question for the merging population. We separate what is guaranteed without growth priors from what is recoverable given admissible histories and a calibrated joint response. The statistical rate is for the stated two-band experiment.

Growth can erase the entire light/mixed/heavy simplex, while with calibrated restrictions a support formula gives sharp bounds for every linear contrast and an operator criterion characterizes universal identification. For an illustrative high-redshift reporting law the exact intrinsic heavy share goes from 65 percent to the interval 25–65 percent on relaxing the growth cap from 180 to 300 Myr. For arbitrary mixing on $[-B,-a]\cup[a,B]$ with $0<a<B$, unit Gaussian errors and $n$ retained observations in a fixed-left-end window of length proportional to $(\log n)^\gamma$ for $0\le\gamma\le1/2$, the log reciprocal minimax absolute error for the right-band mass is asymptotic to $\log((B+a)/(B-a))\log n/[4(1-\gamma)\log\log n]$, with a half-line giving the $\gamma=1/2$ constant.

Normalize histories by the probability of retention, compare attainable catalogues, and match a tilted polynomial estimator to two positive populations cancelling the corresponding moments. The full-observation near-polynomial order has a precedent in Nguyen et al. The precise two-band constant and window interpolation are the focus of the rate claim.

[QingyunQian, submission 3930](https://github.com/OpenRSI-Foundation/physics-commons/issues/3930) gives the joint-delay screen and noiseless selection-weighted frontier. We add reporting errors coupled to triggering, an exact response-space criterion, attainable bounds with population constraints, finite-catalogue tests and a sharp window-dependent estimation law.

[Volonteri et al.](https://arxiv.org/abs/2110.10175) · [Toubiana et al.](https://arxiv.org/abs/2106.13819) · [Lensing and selection](https://arxiv.org/abs/2607.03345) · [Little Red Dots](https://arxiv.org/abs/2612.03906) · [Convex testing](https://arxiv.org/abs/1311.6765) · [Moment methods](https://arxiv.org/abs/1807.07237) · [Tai and Aragam](https://proceedings.mlr.press/v202/tai23a.html) · [Nguyen et al.](https://arxiv.org/abs/2612.13478)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Diagnostics cover shared growth, response inversion, testing, tilted-moment cancellation, conditional divergences and two four-cell mock catalogues. The rate proof is analytic.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
