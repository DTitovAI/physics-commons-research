# PC-3405 · Sharp excitation thresholds for joint identification and stabilization of a monitored qubit

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3405) · [Proof](proof.md) · Proposed full solution

For a damped qubit with an unknown vector of homodyne couplings I construct a positive adaptive filter and a feedback law that drives the state to its dark target while consistently estimating the vector. On dyadic epochs of length $2^j$ with amplitude comparable to $2^{-\alpha j}$, the sharp full-ball condition is $0<\alpha\le 1/4$ for a constant drive within each epoch and $0<\alpha\le 1/2$ for a sinusoid at one fixed frequency. For pairs with identical static linear response, adjacent-bin correlations recover the missing parameter and the record relative entropy grows on the fourth-power scale under constant driving, versus the second-power scale with modulation.

Proposed full answer to the sufficient-conditions and construction question in this explicit family. The known unobserved decay rate is $b_0>0$, the parameter ball has $b_0<R^2<2b_0$, and the feedback gain is chosen predictably at each epoch. The parameter estimate converges almost surely in the stated regimes. Both trace-norm errors vanish in mean. Above the respective thresholds suitable distinct parameters have equivalent infinite record laws, making simultaneous consistency impossible for these designs. The result makes no universal controllability claim. The accompanying program checks the filter equations, the exact two-bin moment and the frequency response. The probability limits and information bounds require review of the proof.

## Scope and earlier work

For the simplest test case, take background decay one and coupling amplitudes 0.8 and 1.25. Their static slopes agree exactly at 40/41, yet they have different relaxation times. Section 4 uses the correlations of consecutive observations to separate them. Section 3 shows why a periodic probe removes the ambiguity already at first order. At decay exponent 1/3 the static experiment cannot consistently identify both parameters, while the modulated one can.

The review poses joint convergence under feedback. Adaptive tuning and online inference have an extensive literature. Likelihoods, signal correlation formulas and fitting moments are established methods. The contribution proposed here is a pair of matching positive and negative results for decaying, history-dependent excitation. In particular the proof bounds relative entropy directly for candidate filters driven by the same observations and uses conditional concentration within epochs. It needs no stationarity assumption on the closed loop. The known dissipative channel is essential to the stability estimates. There is no claim about stabilizing an arbitrary target.

For comparison the related Physics Commons issues [276](https://github.com/OpenRSI-Foundation/physics-commons/issues/276), [326](https://github.com/OpenRSI-Foundation/physics-commons/issues/326) and [339](https://github.com/OpenRSI-Foundation/physics-commons/issues/339) concern conditional factorization, sampling and mixing respectively. [301](https://github.com/OpenRSI-Foundation/physics-commons/issues/301) concerns photon production in an oscillator. None of these statements is used as a theorem here.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Liang et al., question on adaptive feedback, p. 38](https://arxiv.org/pdf/2609.06111#page=38) and [Enami and Ohki, adaptive stabilization](https://arxiv.org/abs/2110.00172).
- [Likelihood inference from quantum records](https://arxiv.org/abs/1212.5700), [online parameter estimation](https://arxiv.org/abs/2403.04648) and [Catana, Bouten and Guta, quantum Markov asymptotics](https://arxiv.org/abs/1407.5131).
- [Tilloy, exact signal correlators](https://arxiv.org/abs/1712.05725), [Guilmin, Rouchon and Tilloy, realistic measurements](https://arxiv.org/abs/2212.00176) and [estimation from correlations](https://arxiv.org/abs/2410.11955).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python, rational arithmetic and NumPy for deterministic checks.
