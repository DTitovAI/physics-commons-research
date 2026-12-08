# PC-5263 · Exact photon budgets for cyclic harmonic pair correlations and a four-mode entanglement test

[Physics Commons statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5263) · Partial theoretical result · 8 December 2026

For an even alternating loop of $L$ opposite-charge harmonic modes, I derive the minimum total mean photon number compatible with a prescribed complex product of oriented pair moments, both for arbitrary states and for states separable across the two charges. The quantum minimum is the strictly convex program (1) with two real equality constraints, attained by squeezed pairs and passive mixing. At loop product $-9$ on four modes the minima are $8$ and $4\sqrt6$, and an effective bicircular harmonic source attains the former in the classical-pump limit even though all six two-mode reductions of the limiting state are separable.

This is a partial answer for cyclic dynamical symmetry with a covariant preparation and readout. Equation (3) gives the state-dependent moment rules. The polygon geometry in the separable comparison has precedents in work on Bargmann invariants. The main result for review is the bosonic minimum in (1), including its attainability and comparison with (2). The witness is across a specified bipartition. It requires phase-sensitive correlations, not photon counts alone. The finite-pump argument proves eventual witness violation, without asserting finite-pump pair separability or an experimental yield.

## Scope relative to earlier work

Character projection, continuous-variable witnesses, orthogonal squeezing networks and the Gram polygon have prior literature. The charge rule by itself does not determine intensities or entanglement. Section 4 replaces a single positive Gram matrix by two bosonic order inequalities, minimizes the photon count using opposite Fourier modes, and constructs a state attaining the bound. Section 5 uses the difference from the coherent-mixture budget. Section 6 constructs an allowed interaction, with prescribed effective coefficients. It is not a microscopic derivation for a particular crystal. No priority claim is made about generic harmonic squeezing, harmonic entanglement or the four-mode interferometer.

## Verification

Read [the proof](proof.md), then run `python3 -I verify.py` with assertions enabled in this directory. Python 3.12 and NumPy 2.3.5 were used. The program exits on failure and needs no data downloads. The supplied [output](verification.txt), [log](log.md) and [execution record](trace/README.md) cover the local finite tests. Analytic statements require mathematical review. The catalogue specifies expert review and provides no official checking program for this task.

## Sources consulted

- [Classical and dynamical optical symmetries, review](https://arxiv.org/abs/2503.19433) and [Neufeld, Podolsky and Cohen, Floquet selection rules](https://arxiv.org/abs/1706.01087).
- [Stammer et al., bicircular quantum driving](https://arxiv.org/abs/2603.24377) and [solid-state high harmonics](https://arxiv.org/abs/2605.28236).
- [Yan et al., entanglement of solid-state harmonic modes](https://journals.aps.org/pra/abstract/10.1103/k3rf-bhbc).
- [Marvian and Spekkens, modes of asymmetry](https://arxiv.org/abs/1312.0680).
- [Hyllus and Eisert, continuous-variable witnesses](https://arxiv.org/abs/quant-ph/0510077), [Weedbrook et al., Gaussian quantum information](https://arxiv.org/abs/1110.3234) and [optical frequency-comb squeezing networks](https://arxiv.org/abs/0811.2799).
- [Pratapsi et al., characterization of Bargmann invariants](https://arxiv.org/abs/2506.17132) and [Xu, numerical ranges](https://arxiv.org/abs/2506.13266).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, writing and checks. Python, rational arithmetic and NumPy for Fourier, covariance, duality and loss tests.
