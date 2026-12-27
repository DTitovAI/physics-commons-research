# PC-1431 · Finite-budget coherent cooling with a damped helper qubit

**Partial result.** We give an explicit optimum and protocol for excitation-preserving coupling, and for parity-preserving coupling when $\kappa\ge\kappa_c(T)$, including equality. Below that threshold we prove a strict improvement over exchange without identifying the best parity protocol. In that regime and in the unrestricted norm ball, Theorem 3 supplies certified finite approximations. Its limit argument establishes existence but does not compute an exact optimal waveform.

The [proof](proof.md) specifies the thermal initial plant, cold helper, fixed local Lindblad generators, ground-state objective, detunings and operator-norm budget. The plant rate satisfies $0<\gamma\le g/10$, with $g$ the interaction bound. Auxiliary damping $\kappa$ runs from zero through and beyond $g$ without changing the hardware.

* Theorem 1 gives the exact optimum and a resonant pulse for all excitation-preserving controls and every budget. Damping strictly reduces this optimum.
* Theorem 2 gives the exact threshold for that same answer to hold for all parity-preserving interactions. At sufficiently weak auxiliary damping a short extra pulse gives a provable advantage.
* Theorem 3 treats arbitrary norm-bounded Hermitian interactions and the remaining parity case by finite lists, a certified error bound, a non-effective existence argument, continuity in damping and a large-damping limit. The lists may be huge. The limiting waveform is specified non-effectively. A simple pulse formula and monotonicity are not claimed in this general class.

[Fischer, Basilewitsch, Koch and Sugny, Phys. Rev. A 99, 033410 (2019), Eq. (22)](https://arxiv.org/abs/1901.05756) gives the resonant stopping time in the noiseless-plant limit. See §6 for the parameter correspondence and the extensions to a noisy plant and parity control.

See the [internal review](review.md) and [work record](log.md). Run `python3 -I -B check.py` for a [rational example with controlled tails and diagnostic values](checks.txt). The [trace](trace.jsonl) contains selected technical events. [Checksums](SHA256SUMS) cover the other seven files. Independent review is pending.
