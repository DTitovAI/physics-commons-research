# PC-90011 · Entanglement ceilings and postselection cost in a monitored chain

Each additional step in a cut of the final circuit gives a strictly better necessary bound on the target entanglement density. At measurement probability 1/2 the two-step bound reduces the proposal's ceiling by over 29%. A separate argument reduces the quadratic upper coefficient on the cost of extracting one good trajectory. The existence and scaling questions remain open.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Python 3.9+ with the standard library checks the finite cut identities, witnesses and Pauli counts. The rank, probability and asymptotic arguments are analytical. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Kangqiao Liu, proposal #300](https://github.com/OpenRSI-Foundation/physics-commons/issues/300), circuit, PPT optimization, admissibility and reference bounds.
- [Skinner, Ruhman and Nahum, Measurement-Induced Phase Transitions in the Dynamics of Entanglement](https://arxiv.org/abs/1808.05953), tensor-network cuts. [Zabalo et al., Operator scaling dimensions and multifractality at measurement-induced transitions](https://arxiv.org/abs/2107.03393), measurement-record entropy.
- [Hamazaki et al., review of monitored quantum systems](https://arxiv.org/abs/2512.19922) and [Li, Optimal Controlled Quantum Instrument for Monitored Many-Body Dynamics](https://arxiv.org/abs/2611.33472), context on trajectory costs and controlled instruments.
