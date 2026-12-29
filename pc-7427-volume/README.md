# Dispersive Kerr fiber with a band-limited coherent receiver

**Partial result for [PC-7427](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7427).** Both the lower and upper estimates refer to the same continuous defocusing channel on the line. Its second derivative has the unbounded quadratic dispersion law. The launch, distributed noise and receiver have bandwidth one in normalized units. Frequencies generated outside this band propagate. The receiver gets one complex sample per unit time with additional independent detector noise.

## What changes from [#13428](https://github.com/OpenRSI-Foundation/physics-commons/issues/13428)

* **Small noise.** Fix any positive finite power budget, dispersion and Kerr coefficients. With zero spectral loss, distributed variance per unit length and detector variance both proportional to $\epsilon$, we obtain $C=\log_2(1/\epsilon)+O(1)$. [Theorem 1](proof.md) gives an explicit positive lower constant. The duration tends to infinity first. The construction uses a fixed, possibly small fraction of the allowed power. It pays for a vanishing taper at the band edge through a finite volume cost.
* **Fixed noise.** [Theorem 2](finite.md) improves all four numerical lower thresholds from [the preceding code](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/coding.md) and [its loss appendix](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/filtered.md). Here $D=\pi^{-2}$, $\gamma=P=1$, length one, and the real loss rate is $\alpha(\omega/\pi)^2$. Every lower threshold is strict. Rates are bits per normalized time unit.

| Loss coefficient | Both noise variances | Prior lower | New lower | Unchanged upper |
|---|---:|---:|---:|---:|
| 0 | .001 | 3.53 | 4.58 | $\log_2(1002)$ |
| 0 | .0001 | 5.63 | 6.97 | $\log_2(10002)$ |
| each fixed $0<\alpha\le.05$ | .001 | 3.47 | 4.09 | $\log_2(1002)$ |
| each fixed $0<\alpha\le.05$ | .0001 | 5.57 | 6.33 | $\log_2(10002)$ |

The finite calculation uses Gaussian codes and a joint estimate of three errors. At zero loss the receiver predicts the in-band part of the cubic using a mass-preserving Hamiltonian flow. A weighted Gaussian moment bound retains the reduction of the error after projection. For positive spectral loss the improved moment bound also helps a linear reference. Both proofs use the same final volume estimate. The operational decoder is a proof of existence with no assertion of practical complexity.

**Open.** The fixed-noise bounds do not meet. The bounded additive term in the small-noise formula is undetermined. There is no modulus in duration for the [earlier limiting optimization, (3)](https://github.com/DTitovAI/physics-commons-research/blob/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity/proof.md). No assertion is made about vanishing detector noise alone with distributed noise fixed, a focusing drift, or the high-power limit at fixed noise.

## Dependencies and related work

The proofs import the real-line construction, the growing-circle comparison of the actual channel observations and the energy converse from [the pinned previous paper](https://github.com/DTitovAI/physics-commons-research/tree/2b6164212a60ff5c7d8f145a9426b14eb0f7d33e/pc-7427-capacity). Positive loss additionally uses [#12343](https://github.com/OpenRSI-Foundation/physics-commons/issues/12343) with the radius correction in the linked loss appendix. [Bo Chen, #10768](https://github.com/OpenRSI-Foundation/physics-commons/issues/10768) uses a bounded dispersion multiplier. The smooth observation comparison in the previous proof builds on that work. The present changes concern what signals are sent, how comparisons are made in the receiver, and the distortion and volume estimates.

[Yousefi, Kramer and Kschischang](https://arxiv.org/abs/1502.06455) study a discretized NLS upper bound. [Sefidgaran and Yousefi](https://arxiv.org/abs/2011.11341) study segmentation and signal-to-noise scaling in split-step models. [Yousefi](https://arxiv.org/abs/1610.06458) considers rising input power. Here the permitted input power and the differential equation stay fixed as the two variances decrease together. [Reznichenko et al.](https://arxiv.org/abs/2106.11586) use a small-nonlinearity expansion. Our small launch set uses an absolutely converging majorant with a fixed radius, and the finite calculation uses no truncation of the physical nonlinearity.

[Kazakopoulos and Moustakas](https://arxiv.org/abs/2502.17702) study spectral efficiency via scattering data at low noise. Related achievable-rate strategies include [sequence selection](https://arxiv.org/abs/2106.04097), [shaping and detection](https://arxiv.org/abs/2112.03796) and [successive interference cancellation](https://arxiv.org/abs/2403.15240). Our bounds use the stated raw samples for decoding and charge the launch energy on the full line. The comparisons are about model, observable and limit. No priority claim across all optical channel models is intended.

## Reproduction and review

Use Python 3.9 or later, standard library, assertions enabled, from this directory. The first three commands together produce [checks.txt](checks.txt).

    python3 -B certify.py
    python3 -B replay.py
    python3 -B identities.py
    python3 -B control.py

[certify.py](certify.py) and [replay.py](replay.py) take [witness.json](witness.json) as fixed inputs. They use distinct arithmetic and meshes for the same inequalities. [identities.py](identities.py) checks the integral constants, signs on finite examples, moment factors and rounded rows. [control.py](control.py) sets the three savings in (F5) to zero. With the same triples it gives diagnostic rates about 4.235 and 6.506 instead of certifying the new zero-loss thresholds. That test is sensitive to the savings but does not bound the performance of all other receivers.

The programs verify finite inequalities. The PDE, concentration, coding and asymptotic arguments require mathematical review. [Work log](log.md) · [Selected timestamped records](trace.jsonl) · [File hashes](SHA256SUMS)
