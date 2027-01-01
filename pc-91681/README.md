# PC-91681 · Pauli outcome criteria and simultaneous Wigner negativity for Haar states at large odd primes

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Theorem 1 handles neighborhoods of Pauli eigenspaces and of stabilizer states in all odd prime dimensions. Theorem 2 gives a negative value in every plane simultaneously for Haar states outside an explicitly bounded exceptional set. Theorem 3 covers a missing Pauli outcome for two qutrits. The nontrivial stabilizer cases are included for clarity in §1.

## Reproduction

Run `python3 check.py` with Python 3 and NumPy 2.5.5. The script uses integers to evaluate all 45 unordered pairs of complementary planes and all 40 Pauli lines for the 87,381 rays in §6. The illustrative values of the probability bound at the end use floating point. Compare with [output](check.txt).

## Scope and provenance

The universal claim for arbitrary states with trivial stabilizer remains open. The probability bound can exceed one at small primes. The finite integer check covers only the stated alphabet of amplitudes. It does not decide the continuous two-qutrit problem.

[Xiaotian Li, problem proposal #17949](https://github.com/OpenRSI-Foundation/physics-commons/issues/17949) · [Ramya and Prakash, Wigner Negativity and the Shape of a Quantum State](https://arxiv.org/abs/2612.42029) · [Gross](https://arxiv.org/abs/quant-ph/0602001) · [Gross, Nezami and Walter](https://arxiv.org/abs/1712.08628) · [White and Wilson](https://arxiv.org/abs/2011.13937)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
