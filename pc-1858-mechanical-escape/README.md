# PC-1858 · When compensated shear events give one activation temperature across barriers and when a residual stress breaks it

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001858/) · [Proof](proof.md) · [Internal review](review.md)

An existence answer with explicit statistics, a family of local barriers and a test for failure. We specify an idealized mesoscopic environment. There is no assertion that a generic sheared glass produces the stipulated compensation or that the model classifies all mechanical noise.

Let equal and opposite permanent elastic stress changes alternate on a Poisson strain clock of time rate $\lambda$. A local coordinate of mobility $m$ feels a centered force $\pm a$ and a well $E W(x/(\ell\sqrt E))$. The integrated covariance gives $T=ma^2/(2\lambda)$. With a fixed force margin above the maximum slope and $E_{\min}/T\to\infty$, this calibrated temperature and the common curvature prefactor give asymptotically correct relative rates across the compensated family exactly when $E_{\max}^2/(a^2\ell^2 T)\to0$. The logarithmic criterion is weaker. With an independent diffusive stress imbalance we obtain a limiting random-hazard survival law and convergence of mean lifetimes. Three barriers can rule out even a refit of both common constants.

The two natural half excursions give the killed inverse at a frozen tilt. Bounds on its first two tilt derivatives and the time outside the well core permit a stopped generator argument for the slowly changing stress. A monotone comparison on intervals of fixed bias sign controls long lifetimes.

Qingyun Qian [#3146](https://github.com/OpenRSI-Foundation/physics-commons/issues/3146) obtained an activation law and window bound for Gaussian stress packets at a circular threshold and gave controls on that mechanism. The present probe moves continuously in a periodic landscape with no reset on failure. The modified action for telegraph escape is already known from [Guéneau, Majumdar and Schehr](https://arxiv.org/abs/2409.16951). We derive a uniform accuracy criterion with a common prefactor and a survival law for accumulated residual stress.

[Nicolas et al.](https://arxiv.org/abs/1708.09194) · [Nicolas, Martens and Barrat](https://arxiv.org/abs/1401.6340) · [Guéneau et al.](https://arxiv.org/abs/2409.16951) · [Woillez et al.](https://arxiv.org/abs/1904.00599) · [Woillez, Kafri and Lecomte](https://arxiv.org/abs/1912.04010) · [Korchinski et al.](https://arxiv.org/abs/2101.10688) · [Korchinski and Rottler](https://arxiv.org/abs/2404.08220) · [Vandembroucq and Roux](https://arxiv.org/abs/1104.4863)

## Reproduction

Run in this directory using Python 3 and the standard library only.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks a flat control, 9 mean-time cases at two grid sizes, 27 independent transform values, 3 bias tests and 3 finite corrections to the action.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
