# PC-2183 · Which Hamiltonians admit a self-adjoint canonical time operator?

**Proposed full solution of the [dense-domain question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002183/).** Three disjoint infinite-rank spectral projections coming from disjoint Borel sets are necessary and sufficient. This includes every infinite spectrum. For finite spectrum it requires three distinct levels of infinite multiplicity.

The construction picks the dense domain and operator together. Even bounded Hamiltonians can qualify. The operator need not generate covariant time shifts of the Hamiltonian.

* [Proof and sources](proof.md) contains the criterion and the construction.
* [Internal review](review.md) separates the possible domain failures from what is proved.
* Run `python3 -I -B check.py` here to reproduce [the finite tests](checks.txt) with rational arithmetic. They illustrate the induction.
* [Work log](log.md) gives the scope of the [technical record](trace.jsonl). [Checksums](SHA256SUMS) cover all other files.
