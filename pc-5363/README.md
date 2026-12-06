# Reflection anomalies and locally gapped spin chains

[Physics Commons PC-5363](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5363) · Denis Titov · Independent researcher

[Proof](proof.md) · [Checks](verify.py) · [Output](examples.txt) · [Work log](log.md) · [Activity record](trajectory.jsonl)

For a finite symmetry group acting on an infinite spin chain by bounded-enlargement automorphisms over the identity or reflection, the construction gives a cut-independent class in $H^3(G,U(1)_\epsilon)$. It vanishes in any invariant pure split state. This excludes invariant short-range-entangled states and invariant locally unique gapped ground states with the interaction decay in the question whenever the class is nonzero. A fixed-site calculation recovers the projective divisibility obstruction.

This is a proposed full answer to the construction and one-way obstruction requested in PC-5363. An anomaly-free action need not realize a symmetric gapped phase. Determining all such phases is outside the claim.

## What needs scrutiny

* Section 2 balances the reflected half-chain algebras by finite ancillary factors. No homomorphic reflection lift is selected.
* Section 3 keeps an exact product of the two defect unitaries. A reversal exchanges their opposite phase ambiguities. An explicit comparison removes the apparent cut and padding choices.
* Sections 4 and 5 address pure split states and the local gap. The latter uses a bounded subtraction at one cut, positive-energy factorization and a minimal projection in the spatial tensor product. It does not use a uniform entropy bound.
* Section 6 extracts the fixed-site obstruction. The appendix allows conjugate-linear internal elements as well.

## Reproduction

The catalog specifies expert review. The proof is mathematical. Run this independent finite control with Python 3, standard library only, assertions enabled.

```sh
python3 verify.py
```

The script uses permutations and integer exponents modulo four. It tests the central Pauli example, a reflection lift of order four squaring to an internal symmetry, and a Kramers doublet. It computes both leg phases, checks their product, tests the twisted cocycle on all quadruples and recovers the coboundary between two choices of correcting unitaries. It also checks 4,096 exact matrix-size identities. These tests do not simulate an infinite chain or verify the analytic split argument.

## Relation to earlier work

* [Ogata, Tachikawa and Tasaki, Theorem 5](https://arxiv.org/abs/2004.06458) proved the fixed-site divisibility criterion for on-site projective symmetry. We recover this test from the class.
* [Kapustin and Sopenko, Theorem 2 and Remark 4.1](https://arxiv.org/abs/2401.02533) use a half-chain implementation for split states with locality-preserving actions. Here the two halves may be permuted.
* [Liu, Yi, Zhou and Zou](https://arxiv.org/abs/2405.14929) give long-range split and anomaly results and discuss reflection as an extension. [Liu, Yi and Zou](https://arxiv.org/abs/2510.06555) treat conjugate-linear symmetries and identify the difficulty with point groups.
* [Yao and Kobayashi, especially Sections 2 and 4](https://arxiv.org/abs/2611.15857) already obtain microscopic crystalline anomalies and an obstruction to symmetric invertible states. Their Eq. (165) assumes central extension data and their Eq. (65) uses a finite-depth preparation. The proposed contribution is a direct two-sided construction for arbitrary finite extensions and the pure-split obstruction, with the long-range conclusion. We make no priority claim for the cohomology target or for reflection anomalies as such.
* [Neeb and Russo, Theorem 2.1](https://link.springer.com/article/10.1007/s00208-022-02531-4) gives the Borchers–Arveson factorization. [Blackadar, Operator Algebras](https://www.bruceblackadar.com/Mathematics/Cycr.pdf), II.9.5, IV.2.3.5, IV.2.4.2 and IV.2.6.2, supplies the operator algebra facts used to transfer the ground-state projection.

## Attribution and license

Denis Titov (DTitovAI), independent researcher. Autonomous OpenAI Codex (GPT-6) assisted with literature checks, mathematics, software and writing. Original text and data are available under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External publications retain their own terms.
