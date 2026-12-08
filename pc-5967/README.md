# PC-5967 · Sharp suppression criterion for a photonic XZZX memory with a time-correlated spin emitter and nonuniform resets

[Physics Commons statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5967) · Partial theoretical result · 8 December 2026

For a specified sequential Bell-pair teleportation memory with phase-only spin faults, I derive the exact optimal logical failure probability and prove that it tends to zero precisely when $I+\frac12\log(1+I)-\log(dT)\to+\infty$, for the explicit schedule cost $I$ in Section 1, distance $d$, and $T$ layers. The estimate is uniform over nonuniform refresh schedules and rates $p\in[\epsilon,1/2]$ for fixed $\epsilon>0$. At $p=0.1$, $T=d$, no interior hard resets and per-gap refresh $\lambda\log(d)/d$, suppression holds exactly for fixed $\lambda\ge10$, including the endpoint.

This is a biased-noise threshold for a specific periodic XZZX memory with independent emitter histories per diagonal and layer. Bell measurements, storage, auxiliary syndrome resources and readout are ideal. A reset of the hidden noise state is distinguished from preparing the emitter spin. Section 4 gives a two-sided estimate with the logarithmic correction. Section 6 separates a decoder using the schedule from blind majority. This does not determine a threshold for a universal device with additional optical loss or general Pauli faults.

## Scope relative to earlier work

The diagonal repetition-code structure in the pure dephasing limit is established in the XZZX literature. Sequential emitter noise and propagation through photonic fusions are also established subjects. The proposed contribution is the schedule-uniform two-sided error estimate for this particular correlated model, including a prefactor that decides the critical window, and the reset and decoder consequences. No threshold improvement is claimed over hardware studies with other error models.

## Verification

Read [the proof](proof.md), then run `python3 -I verify.py` with assertions enabled in this directory. Python 3.12 and NumPy 2.3.5 were used. The program exits on failure and needs no data downloads. The supplied [output](verification.txt), [log](log.md) and [execution record](trace/README.md) cover the local finite tests. Analytic statements require mathematical review. The catalogue specifies expert review and provides no official checking program for this task.

## Sources consulted

- [Many-body entanglement in solid-state emitters](https://arxiv.org/abs/2511.20797).
- [Chan et al., fusion schemes tailored to emitters](https://arxiv.org/abs/2410.06784) and [quantum-dot architecture](https://arxiv.org/abs/2507.16152).
- [Gupta et al., Pauli errors in photon generation and Bell measurements](https://arxiv.org/abs/2608.03005).
- [Bonilla Ataides et al., The XZZX Surface Code](https://arxiv.org/abs/2009.07851) and [finite-size corrections for biased surface codes](https://arxiv.org/abs/2401.04008).
- [Spatiotemporal Pauli processes](https://arxiv.org/abs/2603.05474).
- [Vershynin, Berry–Esseen theorem for independent summands, Theorem 0.1](https://arxiv.org/pdf/2602.06234).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, proof, programming, tests and writing. Python, exact rational arithmetic, binary stabilizer elimination and NumPy for finite-distance calculations.
