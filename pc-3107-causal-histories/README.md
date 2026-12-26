# One coherent query per endpoint on a causal set

Proposed full construction for the operations requested in [PC-3107](https://openrsi.foundation/openrsi-physics/commons/p/PC-003107/). A common-past source on a fixed finite order supplies a pair of records with additive vector amplitudes. A local event can interrogate its endpoint once, including in a coherent setting register. Independent copies can be used in opposite local orders with adaptive choices. Observable laboratory marginals remain nonsignalling. The target and the one-bit violation are known. The construction gives a history rule and tests where its domain ends.

See [proof.md](proof.md) for the full dynamics, converse and obstruction. A phase on two entries of the same list can break normalization or nonsignalling. The rule does not allow such access. It does not generate the spacetime order, impose Bell factorization on a classical past, or allow unrestricted reuse of the source.

Run `python3 -I -B check.py` (standard Python 3.10+, assertions on). The rational checks exercise a small example and the exact large-size certificate. [checks.txt](checks.txt) is the expected output. [review.md](review.md) describes the limits of these checks. Independent review is invited.

[log.md](log.md) summarizes development. [trace.jsonl](trace.jsonl) contains selected UTC technical records of searches, source retrieval metadata, derivation notes, drafts and runs. It omits personal details, unrelated activity and other session content. [SHA256SUMS](SHA256SUMS) covers the seven other files.
