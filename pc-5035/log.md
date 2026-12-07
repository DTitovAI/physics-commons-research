# PC-5035 research log · 7 December 2026 UTC

Started with the concentration question in the public construction card. Compared cryptographic Hamiltonian learning, local readout in adaptive circuits, and the distinction between learning entanglement and predicting a fixed exchange. PC-418 concerns non-Abelian eigenstate thermalization and PC-5973 concerns Gauss sums. Neither poses this construction problem.

The first design used independent entangled bonds. It allowed cuts that split no bonds when the individual spins were taken as sites. Replaced it by a layer of disjoint partial swaps with different color steps on the two sides. The new wiring gives every shared pair of output spins exactly one common bond in its input support. This allowed a lower bound on mutual information using disjoint supports. The two-spin readout keeps a quarter of its original correlation. The density-of-states argument separately required bounded occurrence and arithmetic rows with no reused internal sums. A gap estimate by itself would not justify logarithmic inverse temperature.

Built and checked the Boolean network from just the public data. Tested the quadratic root rule, arithmetic penalties, two-spin exchange, local spectra and graph identities. The first fault-injection test accidentally tried to encode modulus 77 in six bits. The test caught the truncation. Replaced that toy width with eight and added an input-width assertion. The replay includes 300 corrupted arithmetic trials. The small arithmetic stress tests include unequal prime widths, independently of the distribution in the hardness hypothesis.

The sample k=5 circuit is a logical construction specifying 14,653,584 spins. Only local spin matrices, wiring and classical logic are tested. A state vector of that many spins was never simulated. None of the finite checks establishes the complexity assumption.

Compared the public problem statement with related posts and the open and closed GitHub discussions. The snapshot on 7 December included 316 issues and 1,451 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.
