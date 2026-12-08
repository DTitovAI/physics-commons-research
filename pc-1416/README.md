# PC-1416 · Quadratic readout time under fluctuating clock noise

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1416) · [Derivation](proof.md) · [Verification output](verification.txt)

A two-dimensional local analog simulator encodes a circuit in static hopping interactions. Measuring one output spin estimates its acceptance probability. For a path of $N$ positions, a sufficient evolution time per run is $O(N^2[1+\log(1/\epsilon)])$. At fixed accuracy the quadratic dependence on $N$ is necessary in the worst case for this readout.

The guarantee allows bounded, time-varying clock disorder and position dephasing bounded above and away from zero. Integrated hopping must remain nonzero on every edge in each unit window, as quantified in (1). The uniform bound applies to the clock. General logical decoherence at fixed strength is outside the guarantee. The complexity obstruction is worst-case and conditional on BQP differing from BPP.

## Replay

Run **python3 -I verify.py** from this directory with Python 3.9 or later and assertions enabled. The script uses only standard-library arithmetic. It checks a rational quantum circuit, explicit conservative time constants, small time-dependent trajectories and a disconnected negative control. Section 6 of the proof gives the error budget for the integrated signals. The program does not certify asymptotic complexity. The project lists expert review.

See the [work log](log.md) and [selected technical record](trace/README.md).

## Sources

- [1] J. Preskill, [Quantum Computing in the NISQ era and beyond](https://arxiv.org/abs/1801.00862). Motivation for the problem.
- [2] R. Trivedi, A. Franco Rubio and J. I. Cirac, [Quantum advantage and stability to errors in analogue quantum simulators](https://arxiv.org/abs/2212.04924). Prior stability and advantage framework.
- [3] V. Kashyap et al., [Accuracy Guarantees and Quantum Advantage in Analog Open Quantum Simulation with and without Noise](https://doi.org/10.1103/PhysRevX.15.021017). Prior circuit encoding and hardness for local Lindbladian observables.
- [4] D. de Falco and D. Tamascelli, [Noise-assisted quantum transport and computation](https://arxiv.org/abs/1212.2565). Cursor transport and the risk of decoherence between branches.
- [5] D. Fang, J. Lu and Y. Tong, [Mixing Time of Open Quantum Systems via Hypocoercivity](https://arxiv.org/abs/2404.11503). Background on relaxation via coupling to dissipative degrees of freedom.

Denis Titov · Independent researcher · AI-assisted work with OpenAI Codex (GPT-6).
