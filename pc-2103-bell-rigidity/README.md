# PC-2103 · Only the Bell basis removes the advantage of postselection for every entangled mixed pair of two qubits

**Proposed full solution.** Among orthonormal two-qubit bases whose diagonal family contains entangled mixed states, does any basis other than the Bell basis have the stated universal conversion property? The equivalences are ordering, phases and local unitaries.

No. The Bell basis is unique up to the stipulated equivalences. In every other eligible basis there is a relatively open set of pairs of full-rank entangled diagonal states with simple spectra for which conversion succeeds with positive probability by local filters and classical communication but is impossible by any deterministic separable channel.

The universal property would force states related by reversible product filtering to be locally unitarily equivalent. Comparing rank-two mixtures on different supports fixes the bilinear Gram matrix up to signs. In the remaining symmetric case a transposition has negative determinant. A reflection preserving the input state corrects that sign for an invertible product filter, whereas no local unitary can implement the permutation on a simple spectrum. A separable interior correction extends the separation to an open set.

The known Bell direction is used for sufficiency. The claimed contribution is necessity and the open set of separating examples. No general conversion algorithm for arbitrary two-qubit states is claimed.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The program tests the rank-two normal forms, enumerates the signs and permutations, and checks the orientation correction on an equally entangled example. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2103](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2103) · [Y. Lin, concluding discussion](https://arxiv.org/pdf/2402.08166#page=4) · [Liang, Masanes and Doherty, Bell case](https://arxiv.org/pdf/0710.5350#page=5) · [Gheorghiu and Gour, determinant bound and equality](https://arxiv.org/pdf/1205.2667) · [Commons contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) · [related PC-2102 case](https://github.com/OpenRSI-Foundation/physics-commons/issues/4399)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are excluded. Explicit redactions are marked. It is not a full session export.
