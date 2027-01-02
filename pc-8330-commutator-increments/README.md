# PC-8330 · A sufficient spectral form factor test from early local commutator increments and its realization in spin chains

**Partial result.** This is a sufficient test on a resolved trace with specified external inputs. The method also works outside the growth interval when the same sampling, rank and visibility conditions hold. An early exponential growth rate alone gives no such test. [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008330/) · [Proof](proof.md) · [Internal review](review.md)

A sufficient, falsifiable criterion for agreement with prescribed connected spectral form factor bins from the time-resolved growth of a squared commutator in a finite sector. The input includes sector dimension, a bandwidth bound, a stationary state, sector-preserving local probes and a fixed spectral comparison convention. The test can abstain.

With $N=2D(D-1)+2D\binom{D-1}{2}+6\binom{D}{4}$ for dimension $D$, use $2N+1$ early samples up to a common offset. Full increment Hankel rank and exactly $D(D-1)$ frequencies excluded from all nontrivial midpoints certify every signed gap and the unweighted form factor. A disk test transfers bounded sample errors to bin tolerances. The exact criterion is attained on open parameter sets of interacting Ising chains of every finite length at infinite temperature with a single end Pauli probe.

Count the complete fourth-order frequency support. Apply a Prony recurrence and isolate doubled gaps by additive geometry. A boundary-spin induction controls the ordinary-gap amplitudes, including interference from spectator indices. The test uses no exponential growth assumption. Saddle growth alone confers no positive verdict.

[Qian, #3022](https://github.com/OpenRSI-Foundation/physics-commons/issues/3022) controls a weighted return by probe calibration and flatness or discrepancy bounds. Here full frequency visibility replaces weight calibration. A nearest-neighbor construction uses the entire many-spin Hilbert space.

[Xu and Swingle](https://arxiv.org/abs/2202.07060) · [García-Mata et al.](https://arxiv.org/abs/2209.07965) · [Cotler et al.](https://arxiv.org/abs/1706.05400) · [del Campo et al.](https://arxiv.org/abs/1702.04350) · [Zhang and Sarovar](https://arxiv.org/abs/1401.5780) · [Moitra](https://arxiv.org/abs/1408.1681) · [Symmetry comparison](https://doi.org/10.1103/cygd-xcs3) · [Ising networks](https://arxiv.org/abs/2607.02463) · [Spectral diagnostic](https://doi.org/10.21203/rs.3.rs-9329643/v1) · [Saddle example](https://github.com/OpenRSI-Foundation/physics-commons/issues/2855)

## Reproduction

Run in this directory using Python 3 and only the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script uses exact arithmetic for nine increasing samples with an offset, an error certificate, a four-dimensional example with 54 visible nonconstant lines and 12 marks, and spectator and collision obstructions. The all-length construction is analytic.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
