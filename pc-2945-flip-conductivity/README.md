# PC-2945 — Equilibrium transport and long-wave response with velocity flips alone

Denis Titov · Independent researcher

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2945) · [Main result and proof](proof.md) · [Volume and time limits](limits.md) · [Static replacement](replacement.md) · [First anharmonic correction](harmonic.md) · [Unpinned extension](unpinned.md)

**Partial result.** For the pinned quartic chain, the equilibrium Green–Kubo coefficient in the Abel sense exists, is finite and strictly positive, and determines the slope of the variance of integrated current. The order of limits is volume first. Two static bounds on the associated diffusivity also bound the exponentially time-averaged long-wave response at linear order. As the product of temperature and anharmonicity tends to zero, both bounds can be matched through their linear term. That term is positive.

The key step is an adjacent-pair test using the reciprocal curvature of the spring. The commutator of two single-site Hamiltonian fields gives a difference of kinetic energies. This is exactly the term one needs, both for the total current and for a spatially varying test.

The unpinned appendix uses the same identity to obtain a positive lower bound for smooth uniformly convex springs of polynomially bounded growth. For an even potential with $V''(0)=a$ and $V^{(4)}(0)=6b$, the zero-pressure conductivity is $(a+3bT/a)/(4\gamma)+O(T^2)$ at low temperature, with flips at rate $\gamma$ per site.

**Open part.** A nonlinear heat equation for a fixed macroscopic profile requires control beyond linear response. Even for the response we do not identify a single limiting kernel for arbitrary fixed anharmonicity. No full hydrodynamic limit or equality between an open-system stationary current and the equilibrium coefficient is asserted.

## Source comparison

* [Canestrari, Liverani and Olla](https://arxiv.org/abs/2310.13338) consider harmonic interactions with a fast deterministic perturbation. [Komorowski, Olla and Simon](https://arxiv.org/abs/2609.11229) treat a harmonic chain with flips. Earlier submissions [833](https://github.com/OpenRSI-Foundation/physics-commons/issues/833) and [834](https://github.com/OpenRSI-Foundation/physics-commons/issues/834) concerned harmonic transport. Their methods of moment closure do not directly cover quartic bond forces. No results of either submission are assumed here.
* [Darshan, Iacobucci, Olla and Stoltz](https://arxiv.org/abs/2507.11319) investigate a related periodically forced pinned anharmonic chain numerically. This work considers equilibrium rings and a derivative of their response.
* [Bernardin and Olla, §§4–6](https://arxiv.org/pdf/1105.0493) give the variational setting and bounds for an unpinned chain. Their §6.2 explains the difficulty of a lower bound with flips alone. The adjacent-pair correction works on the pinned model and gives a separate lower bound for the uniformly convex unpinned case in their zero-pressure Green–Kubo setting. The proof uses finite rings and justifies the time-correlation limit without a superquadratic infinite-generator assumption.

## Reproduction

Run in this directory with Python 3 and assertions enabled. Use a Mathlib project for Lean at the revision in [lean-report.json](lean-report.json).

~~~
python3 -IB checks.py
python3 -IB scales.py
python3 -IB unpinned.py
lake env lean Chain.lean
~~~

[Sign-sector check](checks.py) and [output](checks-output.txt). [Gaussian derivative check](scales.py) and [output](scales-output.txt). [Unpinned test](unpinned.py) and [output](unpinned-output.txt). [Six auxiliary lemmas](Chain.lean). The scripts and algebra lemmas do not formalize the analytic limits. The catalogue specifies expert review.

[Work log](log.md) · [Technical events](trace.jsonl). The latter is a normalized technical selection from interactive work with OpenAI Codex. It includes source checks, derivation summaries, file construction and changes, test commands and results. Event times refer to UTC recording. Local identifiers are removed. Replaying all write, append and replace events in order reconstructs the other files in this directory. Independent mathematical review is requested.

Original text and data are licensed under CC BY 4.0 and original code under Apache-2.0.
