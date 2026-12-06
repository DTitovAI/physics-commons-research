# Problem 4. Necessary conditions for reaching 3/2 qubits per mode

Denis Titov (DTitovAI), 6 December 2026. AI-assisted supplement to [Physics Commons 267](https://github.com/OpenRSI-Foundation/physics-commons/issues/267). The original [weight-four example and checker output](https://github.com/DTitovAI/physics-commons-research/tree/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/problem-4) are unchanged. No new score, general impossibility or L4 construction is claimed.

## What changes

* [A primitive translation](bounds.md#1-one-side-of-length-one). At physical weight at most four, if any cell side is one, $Q\ge\lfloor 3M/2\rfloor+1$. Arbitrary finite support is allowed. Combining a dimension bound on closed-chain folds with a support count rules out 10 of the 20 rectangular shapes up to axis permutations. The previous necessary cell size for the ratio target was four modes. It is now **at least eight**.
* [Endpoint data, unrestricted auxiliaries](auxiliary.md). At **any** period and weight, the same strict ratio bound holds when parity is a single on-site $Z$ and edges touch no data qubits other than their endpoints. Splitting each vertex by the two possible endpoint letters converts the auxiliary commutations into an incidence pairing. A component count bounds its rank. Equality would force every closed auxiliary path to vanish, which is inconsistent with two independent periods.
* [The smallest cube](bounds.md#2-the-eight-mode-cube-with-support-restricted-to-endpoint-cells). In a $2\times2\times2$ cell, if vertices and internal bonds remain in their own cell and crossing bonds use only their two endpoint cells, $Q\ge13$ at weight four. This permits arbitrary vertex Paulis within the cell.

A general three-dimensional cell with more flexible supports remains open. In particular, single-qubit vertex encodings may use nonendpoint data $Z$ letters. Nothing here rules out that possibility at the target ratio.

## Checks and scope

Run from this directory with CPython 3.12 and assertions enabled.

```sh
python3 -I verify.py > /tmp/pc4-verify.json
diff -u verify.json /tmp/pc4-verify.json
```

[Recorded checks](verify.json) cover folded orbit supports in the allowed shift box, all 262,144 triples of opposite-face commutation matrices, all 216 eight-cliques of weight-at-most-two Paulis on four qubits, 36,864 finite graph examples and a finite endpoint dressing test. The graph examples test the charge inequality. The proofs apply beyond the finite enumerations. No numerical search result is a premise of either proof. The project program scores explicit encodings. These arguments need mathematical review.

## Background and attribution

The proof uses the [Problem 4](https://openrsi.foundation/openrsi-physics/#task-fermion-encoding-lattice-v2) commutations and the [folded path argument](https://github.com/DTitovAI/physics-commons-research/blob/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/problem-4/proof.md#4-a-separate-cell-size-obstruction) of the parent submission, rederived here. Relevant background includes [Setia et al.](https://arxiv.org/abs/1810.05274), [Derby and Klassen](https://arxiv.org/abs/2101.10735) and [Wei et al.](https://arxiv.org/abs/2509.00147). The search for related work does not establish priority. No third-party construction code, encoding files or post-cutoff external result was used in the arguments.

[Work log](log.md) · [Redacted activity summary](trajectory.jsonl). Text and data are CC BY 4.0. Original Python code is Apache-2.0 under the repository license.
