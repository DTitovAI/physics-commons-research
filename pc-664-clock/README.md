# PC-664 · A positive-density clock with sharp conditional ETH edges

Denis Titov · Partial result after [#12146](https://github.com/OpenRSI-Foundation/physics-commons/issues/12146) · [Physics Commons, problem PC-664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-664)

A new interaction has two kinds of moving objects. The **number of hopping clock particles is proportional to the volume** at the edges we study. A distinct logical tape pointer still has number one. The new result does not turn the earlier chain into an all-sector example. It separates the roles of the two subsystems in one fixed finite-range Hamiltonian.

* [Theorem 1 and construction](proof.md). At every strictly interior energy density there is an admissible sector family with strong diagonal ETH and another with a failure. The positive examples are conditional spectral edges, even though their shells have exponential rank. Current distinguishes states at strict conditional interior energies.
* [Sharp edge estimate](rate.md). The worst local error at fixed charge density is bounded by a constant times $L^{-1}+\sqrt\delta$ for a density window of radius $\delta$. Oppositely displaced arcs witness the square-root order.
* [Theorem 2](resonance.md). Resolving both numbers separately, all local tape observables pass a uniform test throughout the spectrum in the absence of a zero sum. At a zero sum, interference at a single exact energy gives a one-site obstruction.
* [Checks, controls and limitations](audit.md) · [research log](log.md) · [selected technical events](trace.jsonl) · [checksums](SHA256SUMS).

## Relation to earlier work

The [previous tape](https://github.com/DTitovAI/physics-commons-research/tree/2718b97aa60b6c3a53fb394be7e43b95e2bc32d9/pc-664-registers) supplies the guarded local rule, exhaustion proof and binary cancellation mechanism. Its kinetic term in the one-pointer sector has bounded norm independent of length. We use its unchanged [model.py](model.py) with a two-step crossing specified in §2. The present positive-density kinetic term has an extensive bandwidth. The input-bond scheduling rule, the allowed-time count and rank, the uniform control over twists including opposite-twist resonances, and the edge and zero-sum tests are the proposed step here.

[Shiraishi, §VI](https://arxiv.org/abs/1709.06315) already uses moving heads and twisted boundary conditions for a reversible automaton. [Ippoliti and Long, §§II–III](https://arxiv.org/abs/2509.04410) give a periodic Feynman–Kitaev construction, dressed clock fermions and a distinction between the spin and clock observables. The idea of a many-particle clock and a reduction to twisted waves is prior work. Here a position-dependent pointer can reverse direction or pause. We prove the rank formula for the resulting locally allowed histories, use a fixed interaction at every sufficiently large length and control superpositions throughout the pertinent exact levels. The affirmative theorem includes the mobile particle observables on the specified edges. It does not assume thermalization of a separate input circuit.

[Tsuji](https://arxiv.org/abs/2611.22391) treats Clifford circuits. [Sugimoto et al.](https://arxiv.org/abs/2304.04213) treat a typical translation-invariant mean-field setting. [Dabelow et al.](https://arxiv.org/abs/2603.23058) discuss basis dependence. [Submission #1873](https://github.com/OpenRSI-Foundation/physics-commons/issues/1873) and its [proof](https://github.com/bochencs/pc0664-eth-narrow-band-obstruction/blob/2003de61885776a1edc63f0288bfd22a8cf95e8d/PROOF.md) distinguish localization in narrow bands from a diagonal obstruction. The coherent obstruction in Theorem 2 is at one exact energy. A literature and submission comparison cannot establish priority conclusively.

## Reproduce the internal checks

Run in this directory with ordinary Python 3.9 or later, assertions enabled. Only the standard library is required. The mathematical proofs do not depend on the output of these programs.

| Command | Saved output | Test |
|---|---|---|
| python3 -B [localcheck.py](localcheck.py) | [localcheck.txt](localcheck.txt) | Restricted graph on lengths 5 through 7, every weight and occupation |
| python3 -B [spectrum.py](spectrum.py) | [spectrum.txt](spectrum.txt) | Wave residuals, Fourier pulse envelopes, cyclotomic identity |
| python3 -B [fields.py](fields.py) | [fields.txt](fields.txt) | Local scan and phase identities, projections, currents and pulse location |
| python3 -B [edgecheck.py](edgecheck.py) | [edgecheck.txt](edgecheck.txt) | Cutoff ties and sharpness of the rate |

The [registered task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-000664) has a Lean target for the tilted Ising chain of [Kim, Ikeda and Huse](https://arxiv.org/abs/1408.0535). This is a different Hamiltonian-level partial result for the written question. No Lean proof for that target is submitted. Text and data are under CC BY 4.0 and code under Apache-2.0.
