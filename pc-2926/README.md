# PC-2926 · A common-frame network self-test for every finite quantum channel with sharp error exponents

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2926) · [Proof](proof.md) · Proposed full solution

For every finite-dimensional CPTP target I give a probability test with independent bipartite sources, switched calibration pairings and a fixed identity route. With the same product input and output maps on both routes, it forces the bypass to be the identity and the effective operation to be the target up to one global complex conjugation, also on inputs entangled with a reference. I give an explicit diamond error bound with sharp square-root dependence on the chosen calibration deficits at zero tomography error, and a sharp linear-in-total-variation bound on Choi infidelity for unitary targets at fixed size.

The protocol extends the wiring and uses complete Pauli data. There is no bound on untrusted dimensions, no side memory between the encoder and decoder, and no assumption that a Bell measurement is ideal on new output sectors. The certified input uses the actual auxiliary state of the tested sources. Section 5 gives a stronger conclusion for extreme channels and a hidden-flag limitation for mixtures. The protocol does not recover a particular environment, and its data cost can be exponential. The two optimal exponents concern different errors, with no optimality claim on constants. Section 8 is a consequence for this protocol only, with no separate Lean claim for PC-2924.

## Scope and earlier work

Equation (1) is the identification statement. Section 2 gives all measurements and scores. Sections 3–4 give the extraction, including a decoder defined even outside the bypass support. The numerical constants in (2) are conservative. Section 6 fixes the attainable exponent for the listed scores. Section 8 proves a separate fidelity result when all conditional distributions are close to ideal and the target is unitary.

The gate network, the use of injection and extraction, auxiliary-state tests and tomography all have precedents below. Testing compatibility with a proposed channel would not by itself identify the operation. A generic pair of pre- and postprocessing maps could absorb the whole target. This is why the same maps must yield the identity on the actual bypass. The proposed contribution is the common-frame construction for arbitrary channels with explicit robustness and obstructions. It uses extra calibration edges compared with the source protocol.

## Verification

Read the [proof](proof.md) and run `python3 -I verify.py` with assertions enabled in this directory. Tested with Python 3.12.14 and NumPy 2.3.5. No downloads or external inputs are needed by the program. See [output](verification.txt), [log](log.md) and [execution record](trace/README.md). The catalogue specifies expert review and supplies no official checker for this problem. The analytic results need mathematical review.

## Sources consulted

- [Sarkar, network gate test, Fig. 2 and outlook](https://arxiv.org/pdf/2508.20185#page=4) and [Sarkar, Orthey and Augusiak, state and measurement tests](https://arxiv.org/abs/2312.04405).
- [Sekatski et al., devices and channel certification](https://arxiv.org/abs/1802.02170), [Wagner et al., instruments](https://arxiv.org/abs/1812.02628) and [Barizien et al., channel and supermap notions](https://arxiv.org/pdf/2606.25124#page=6).
- [Dall’Arno et al., channel compatibility tests](https://pmc.ncbi.nlm.nih.gov/articles/PMC5378235/), [Han et al., Boolean-phase gates](https://arxiv.org/abs/2609.09836) and [Orthey and Stobińska-Moretto, robust qubit tests](https://arxiv.org/abs/2607.04035).
- [Watrous, completely bounded norms](https://arxiv.org/abs/1207.5726).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and verification. Python and NumPy for finite checks.
