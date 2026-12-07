# PC-5035 · An exchange signal that survives concentration

The problem asks for an ensemble where entanglement, a measurable residual and evidence of classical difficulty coexist. Here they coexist in a designed spin-one network. The public input encodes a modular square and a random parity mask. The unique ground state selects one of two local spin sectors on each bond. A single physical pair has normalized exchange 1/16 or 3/16 with equal probabilities. Volume-law entanglement holds for any balanced cut of the individual spins.

The conditional classical lower bound uses average-case hardness of factoring balanced products of two random Blum primes. The existence, entropy and signal calculations are unconditional. After the sector assignment is known, the state is simple to prepare. The example does not require geometric locality or imply a practical speedup. Section 7 of the proof adds an explicit bound on the low-energy density of states.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Python 3.10+ and NumPy are required. Tested with NumPy 2.3.5. The Public class builds the explicit binary checks from k, N, y and r alone. The tests include direct diagonalization of a four-spin block, an independent reduced-density-matrix calculation for the pair readout and a check of the signed arithmetic identity with injected faults. The asymptotic conclusion uses the analytical proof. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [The Grand Challenge of Quantum Applications](https://arxiv.org/abs/2511.09124), discussion of entanglement and concentration. The card also cites [Mele et al. on OTOCs](https://arxiv.org/abs/2609.37890) and the [quantum advantage compendium](https://arxiv.org/abs/2610.32595).
- [Hoory, Linial and Wigderson, Definition 8.1 and Theorem 8.2](https://www.cs.swarthmore.edu/~brody/cs49/f15/docs/expanders.pdf) for the eight-regular expander.
- [Shor](https://arxiv.org/abs/quant-ph/9508027) for quantum factoring. [Rabin inversion notes](https://cseweb.ucsd.edu/~bsy/rabin_func.html) and [Goldreich–Levin notes](https://crypto.stanford.edu/pbc/notes/crypto/hardcore.html) for the reductions.
- Context and scope comparison with [Bravyi and Vyalyi on commuting Hamiltonians](https://arxiv.org/abs/quant-ph/0308021), [hardness of learning ground-state entanglement](https://arxiv.org/abs/2411.04353), [Hashimoto and Kawachi on Hamiltonian function learning](https://arxiv.org/abs/2610.01141) and [Wu et al. on adaptive circuits](https://arxiv.org/abs/2608.15545).
