# PC-5036 · Uniform address bits and a robust single-qubit readout for a fixed sparse positive definite system under a factoring assumption

I construct one uniformly specified real sparse SPD matrix per size, with condition number polynomial in k, and a basis source indexed by 4k⁴ + 2k independent fair bits in a fixed register. A fixed Pauli X expectation in the normalized solution has magnitude above 0.96 for every address, even with factor-two changes of the specified positive weights. Estimation to 1/4 costs quantum polynomial time including preparation and readout, while classical polynomial-time success above 1/2 by a non-negligible amount would factor random balanced Blum moduli with non-negligible probability.

This is an engineered, conditional answer to the ensemble branch. All preprocessing counts. The matrix is fixed per size and the random address is uniform on a designated set of basis indices. In contrast to #317's valid-pair input, the address here contains only independent fair bits. The proof supplies the distributional reduction, signed cycles, perturbation bounds and an explicit inverse circuit. No practical application, unconditional separation, or hardness for generic random matrices is claimed.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer with NumPy (tested with NumPy 2.3.5). The script checks canonical roots, branch constants and small independent weighted clocks. It does not simulate a large factoring circuit or test the complexity assumption. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [The Grand Challenge of Quantum Applications](https://arxiv.org/abs/2511.09124), especially its caveat about reductions from factoring, and [the quantum advantage compendium](https://arxiv.org/abs/2610.32595).
- [Sparse matrix complexity](https://arxiv.org/abs/quant-ph/0606229), [HHL](https://arxiv.org/abs/0811.3171), [matrix functions](https://arxiv.org/abs/2410.13937) and [block encoding](https://arxiv.org/abs/1806.01838).
- [Quantum factoring](https://arxiv.org/abs/quant-ph/9508027), [real gates](https://arxiv.org/abs/quant-ph/0301040), [Goldreich–Levin notes](https://crypto.stanford.edu/pbc/notes/crypto/hardcore.html) and [Rabin inversion notes](https://cseweb.ucsd.edu/~bsy/rabin_func.html).
- My [PC-5035 submission #317](https://github.com/OpenRSI-Foundation/physics-commons/issues/317) uses a related canonical-root bit for spin ground states.
