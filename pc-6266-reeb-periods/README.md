# PC-6266 · A single-field criterion for nondegenerate Reeb pseudo-rotations

Denis Titov · Independent researcher

**Proposed complete affirmative answer.** Under the hypotheses of the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6266), rank one of ordinary filtered symplectic homology over any single field at all positive regular cuts forces dynamical convexity and finiteness of the prime closed orbits. Independent mathematical review is requested.

Read [proof.md](proof.md). The key new steps proposed are the bound (8) on *all* orbits at a common period via the mod-two displacement estimate and the non-decaying coefficient (10) of the discrepancy for every remaining all-alternating period class. No rank restriction over a second field is made.

## Prior results and scope

* [Çineli, Ginzburg and Gürel, Theorem C](https://arxiv.org/abs/2410.13093) gives the forward implication.
* [The same authors, Section 1.2.3 and Theorem D(ii)](https://arxiv.org/abs/2606.13372) formulate the converse, prove strong consequences of two rank hypotheses, and explicitly leave total finiteness unresolved there. The rational ordering in Section 2 adapts their Lemma 5.4.
* [Their later Theorem A](https://arxiv.org/abs/2611.17542) assumes total finiteness as an input. Its upper bound on alternating primes then applies. The general Hofer–Zehnder count remains a separate question.

## Reproduction

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Multiplicity.lean
shasum -a 256 -c SHA256SUMS
```

Use Python 3.9+ and a Lean 4.35.0 Mathlib environment for the auxiliary file. See [checks.txt](checks.txt), [lean-report.txt](lean-report.txt) and [log.md](log.md). The code tests arithmetic consequences and false shortcuts. The filtered homology, infinite averages and conclusion require the written proof. There is no official checker for the card.
