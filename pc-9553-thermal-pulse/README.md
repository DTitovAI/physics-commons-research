# PC-9553 · Delayed detection of a local pulse in a fluctuating fluid and a nonlinear quartic sample law

**Partial result.** A pulse joined to the null trajectory along a moving center gives a bound on the total variation for N trials of min(1, sqrt(N J)/2), where J uses the pulse, thermal intensity and reference velocity increments. The observable likelihood gives the optimal limiting error on the inverse-square or inverse-fourth-power sample scale when its first nonzero coefficient has order one or two. A localized three-dimensional packet at thermal equilibrium has a provably quartic sample scale for a delayed low Fourier component even with a known sign, under an explicit sufficient small-noise condition.

Translate a decaying pulse with the reference velocity at its center. Volume preservation replaces absolute sweeping by a structure function in the entropy cost. Project the resulting change of law to the actual delayed observation. A translation symmetry removes the linear term in the worked example, while two high-frequency packets give a nonzero quadratic transfer.

The example is in thermal equilibrium. The general bounds require reference data or model-based calibration. No universal laboratory threshold, measured turbulent response or cutoff limit is claimed.

## Reading and verification

[Proof](proof.md) · [Nonlinear packet proof](packet.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with the standard library.

    python3 -I -B check.py

The checks cover five packet sizes, a vanishing control polarization, the sign of the surviving convolution, localization, a sufficient positive thermal intensity, and Gaussian score and cost normalizations. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9553) · [Localized inputs](https://arxiv.org/abs/2605.08244) · [Replica comparison](https://arxiv.org/abs/2607.24715) · [Thermal amplification](https://arxiv.org/abs/2401.13881) · [Fluctuating hydrodynamics](https://arxiv.org/abs/2409.13103) · [Change of measure](https://arxiv.org/abs/1203.4023) · [Burgers equation](https://arxiv.org/abs/1009.5948) · [Derivative formulas](https://arxiv.org/abs/1009.1464)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The technical selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
