# PC-5651 · A spectator-dependent fidelity bound and linear auxiliary-photon cost for compressed photonic CZ gates

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5651) · [Proof](proof.md) · Proposed full solution

For parallel CZ blocks with 2q logical qubits per block, I derive conditional process fidelities and success probabilities for three native optical implementations, including a sharp crossover interval when a phase error is shared. If the active bits occupy distinct d-mode photons (d = 2^q, q ≥ 2), a passive block with k extra product photons, vacuum ports and final number selection satisfies F ≤ 1 − (d−2) max(d/2−k,0)/d² at any positive success probability. Exact operation requires at least d/2 extra product photons and I give a construction with 2d+1, whereas placing the active bits together needs only local phases.

The full claim is for the specified circuit family, native input encodings, accepted Choi test and parameterized noise models. It includes preparation, flagged leakage, loss, path dephasing, rail distinguishability and phase calibration, with terminal coincidence selection distinguished from a nondestructive herald. The bound is per split block, covers arbitrary passive mode mixing in that model and does not assert an optimal success probability. It is not a photon count bound with arbitrary free entangled helpers. No chip performance is inferred. In a two-block example identical averaged one-block channels yield 0.9216 or 0.94682856597… conditional fidelity, on opposite sides of the rail value 0.92714908773…. The calculation uses hypothetical parameters.

## Scope and earlier work

Section 2 proves a constraint on the accepted **operation** for arbitrary inputs including populated spectators. The proof uses the two possible signal origins of an output photon after projecting away the propagated auxiliary modes. The estimate is stable under arbitrarily rare acceptance. Section 3 gives the complementary construction, using the familiar nonlinear sign gadget. Sections 4 to 5 compare complete disjoint-block circuits and distinguish coherent phase calibration shared across blocks from independent noise.

The compression principle, optical CZ components and particle-path expansions are established. Tehri and Singh treat multiqudit gates including a state-independent optical construction and count nonlocal entanglers. Our resource result is a converse on the one-particle support of auxiliary light for one passive interferometer with final number selection. A network built with additional heralded entanglers must include the resources used to implement them to apply this bound. The related catalogue Problem 92 concerns dual-rail qubits and an auxiliary Bell pair. Here the obstruction is zero in dimension two and unrestricted entangled inputs are not charged by photon count. No claim is made to improve that success probability or to bound general physical qudit hardware. The numerical reversal is an analytic model example, not a fit to an experiment.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [High-Dimensional Quantum Photonics roadmap](https://arxiv.org/abs/2604.06528), [Lysaght et al., qubit logic on qudits](https://arxiv.org/abs/2411.03878) and [Tehri and Singh, optical compression schemes](https://arxiv.org/pdf/2602.08394#page=2).
- [Knill, Laflamme and Milburn, nonlinear sign primitive](https://arxiv.org/abs/quant-ph/0006088), [Ralph et al., coincidence gate](https://arxiv.org/abs/quant-ph/0112088) and [Kieling, O’Brien and Eisert, controlled phases](https://arxiv.org/abs/0909.2057).
- [Tichy et al., particle paths](https://arxiv.org/abs/1210.2920), [de Gliniasty et al., two-photon state preparation](https://arxiv.org/abs/2405.01395) and [Laha and van Loock, auxiliary rank for Bell measurements](https://arxiv.org/abs/2606.24591).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python, rational arithmetic and NumPy for finite checks.
