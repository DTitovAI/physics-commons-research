# Scope and internal checks for PC-1413

## What the construction establishes

The [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1413) offers a sampling task and the bounded-depth branch. The partial result here concerns accuracy under a specified two-stage noise model. This table maps each requirement to the [argument](submission/proof.md).

| Requirement | Evidence | Boundary |
| --- | --- | --- |
| Local bounded depth | Sections 2–4 specify the constant-size cells, local writes, fixed layers and terminal bases. | The classical output map uses polynomial time. |
| Resilience without full fault tolerance | Sections 3–5 use independent relative bits and optional protection of one measurement basis. | Other gates are trusted. Reset acts on one member of each pair before its coupling. Checks read in Z are immune to the specified final phase flips. |
| Target, rates and accuracy | Sections 1 and 5 give the law, two-sided TV bounds, a necessary and sufficient limit and a finite choice of redundancy. | It is a sample of the polynomial together with its Fourier outcome. No particular polynomial is requested on input. |
| Classical comparison | Withdrawn in §6 after the review. | No separation is claimed, including for the actual output law. |

The construction makes no claim of a threshold for gate-by-gate depolarizing noise or of an efficient simulator for every parameter outside the accuracy region. Estimating the expectation of a single prescribed few-site observable is a different task.

## Comparisons

The [earlier percolation construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/1902) and the [later packet result](https://github.com/OpenRSI-Foundation/physics-commons/issues/4897) use information about a random resource to operate on it. Here all measurements can occur simultaneously at the end. This is an architectural change, with a different microscopic noise process. Their percolation numbers are not noise-rate baselines for this circuit.

The motivation is the noisy-device question of [Preskill](https://arxiv.org/abs/1801.00862). [Caha et al.](https://arxiv.org/abs/2312.09209) obtain a relation separation against restricted-depth classical circuits. [König and Tomamichel](https://arxiv.org/abs/2609.39448) address depolarization in a line. See also the [noisy IQP simulation](https://arxiv.org/abs/2403.14607) and [amplitude-damping simulation](https://arxiv.org/abs/2604.05036) results. A damping process repeated in time throughout a commuting circuit does not describe the local pre-coupling noise here. The coherent parity writes in two bases are part of the physical circuit.

[BMS on sparse and noisy IQP](https://arxiv.org/abs/1610.01808) already treats output noise and classical coding. [Paletta et al.](https://arxiv.org/abs/2307.10729) give a robust sparse IQP protocol. Constant-time random-instance sampling has precedents in [Miller et al.](https://arxiv.org/abs/1703.11002) and [Haferkamp et al.](https://arxiv.org/abs/1908.08069). The ideal joint law already appears, up to an extra uniform label and relabeling, in [Kurkin, Molteni and Dunjko](https://arxiv.org/abs/2612.02404v1). Section 7 gives the identification and credits [Dalzell et al.](https://doi.org/10.22331/q-2020-05-11-264) for the earlier moment analysis. The specific result here is the combination of an offset-dependent triangular map, an unconditional joint sampler and a matching accuracy test for its two noise stages. No claim of first priority for robust IQP sampling is intended.

## Attempts to falsify the derivation

* **Conditioning could erase the relative phase.** The Kraus calculation checks all entries of both two-dimensional parity blocks at five relaxation strengths. Moving a complete reset to after the CNOT changes the odd X parity probability from zero to one half, demonstrating why its placement matters. A direct nine-site calculation enumerates 128 difference strings and all 512 X strings per difference, independently of the symbolic polynomial expansion.
* **A biased coefficient could be compensated by readout noise.** Projection onto the reported cubic terms rules this out. Conversely, replacing the actual coefficient marginal by uniform costs precisely its TV distance. This step is necessary in the lower bound on terminal noise. The moment and pair-correlation identities were tested on every coefficient vector through four variables, including the 16,384 four-variable choices.
* **Sufficient repetition on input could falsely appear sufficient overall.** A separate exact test with three logical variables compares 10,240 joint atom probabilities using the reduced parity law. Tree sizes are specified in the script. At relaxation strength $1/2$, $r=6$, $p=1/4$, $h=1$ the distance is about 0.490021. Increasing only $h$ to 71 gives about 0.007944. At $p=0$ it is 0.007863. These are finite checks of device accuracy only.
* **Insufficient premise in the original §6.** The review identified a trivial baseline exceeding the specified fraction. The original argument has been removed from the claim and proof. Its arithmetic check has also been removed from the script. No replacement classical comparison is proposed.

[Code](check.py) · [Output](checks.txt). Checks are internal and concern finite identities. The general estimates use the proof. No independent expert verification is claimed.
