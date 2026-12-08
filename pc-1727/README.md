# PC-1727 · A two-input net-work formula and a qubit obstruction to universal thermodynamic capacity

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1727) · [Proof](proof.md) · Proposed full solution

The proposed rate is not universally attainable, even with unbounded initial coherence: measuring a qubit in X and recording in Z can preserve the Gibbs state with equal partition functions and have capacity zero but require net work log(3/2)/β per use at βΔ = log 3. With the same nondegenerate Hamiltonian on both ports the measurement instead has optimal net rate Δ/√2, again strictly above capacity. For arbitrary finite channels I obtain the optimal worst-input net free-energy debit by maximizing the energy gain on one input plus the entropy loss divided by β on a second input with the same complementary output, and give simultaneous coherence bounds for vanishing diamond error.

The full claim addresses the universal yes/no question. Section 1 defines the accounting for the general rate theorem: debit every clock, battery and nonthermal ancilla by the loss of their joint free energy, with no credit for correlations with the discarded bath or signal. The converse also constrains stricter budgets covering those losses. The construction allows growing initial investments and does not guarantee a fixed battery shift in every run. Section 6 measures initial coherence by time-translation QFI. For subexponentially vanishing full diamond tolerance ε it gives Θ(n²/ε) if the energy gain varies at fixed complementary output, zero for covariant channels, and Ω(n) to O(n/ε) otherwise. The last case fixes the infimum growth exponent for merely vanishing error, leaving its optimal accuracy dependence open. The measurement example itself is known. The claim concerns its many-use net cost and the general formula. Finite checks supplement the proof.

## Scope and earlier work

The simplest way to audit the negative answer is to read the two qubits in Section 1 and the converse in Section 2. The same-Hamiltonian example gives a capacity upper bound below 0.647 at β = 1 and Δ = log 3 while the net rate exceeds 0.776. The examples have a short clock-and-dephase implementation that bypasses the general extraction algorithm. Sections 3 to 5 prove the rate formula and Section 6 gives coherence costs.

Faist, Berta and Brandão explain the distinction between arbitrary universal Gibbs-preserving simulations, thermal implementations of covariant channels, and a fixed input with coherence. Their conditional erasure strategy motivates the achievability argument. The present converse uses two inputs that give identical discarded states and transfers a tail probability rather than an expectation of an unbounded observable. This is the step that imposes a stronger lower bound. The free-energy credit is operationally generous and should not be confused with a guarantee of exact catalysis. The time-translation parameter and Kraus-span test are familiar from metrology. The extra issue here is the simultaneous net budget.

Tajima and Takagi and the separate one-shot work by Zhang discuss coherence obstructions. Zhang uses a worst-input purified distance for the clock problem and a sharp battery without the clock for the deterministic work problem. This proof uses full diamond norm and includes the clock's net debit. The nearby catalogue problems PC-287 and PC-870 concern one-shot tasks. No resolution of either is claimed. The converse includes all initially supplied nonthermal resources, even if they are correlated with each other. It would not apply with unrestricted free access to a resource initially correlated with the input or bath.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Faist, Berta and Brandão, thermodynamic capacity](https://arxiv.org/abs/1807.05610), [conditional erasure and open question, Sections 6–7 and 9](https://arxiv.org/pdf/1911.05563#page=46) and [Faist, variable work](https://arxiv.org/abs/2601.20155).
- [Tajima and Takagi, coherence of Gibbs-preserving operations](https://arxiv.org/abs/2404.03479), [Tajima et al., resource tradeoffs](https://arxiv.org/abs/2507.23760), [Alexander, initial investment](https://arxiv.org/abs/2612.02405) and [Zhang, one-shot analysis and the X measurement](https://yuxuanzhang1995.github.io/agentic-research/gibbs-channel-costs/).
- [Åberg, coherence reservoirs](https://arxiv.org/abs/1304.1060), [Tajima, Shiraishi and Saito, coherence cost](https://arxiv.org/abs/1906.04076) and [Zhou and Jiang, channel metrology](https://arxiv.org/abs/2003.10559).
- [Keyl and Werner, spectrum estimation](https://arxiv.org/abs/quant-ph/0102027), [Christandl, König and Renner, postselection](https://arxiv.org/abs/0809.3019) and [Kretschmann, Schlingemann and Werner, Stinespring continuity](https://arxiv.org/abs/quant-ph/0605009).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python and NumPy for finite checks.
