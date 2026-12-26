# An operational realization of the almost-quantum set

Proposed full solution to [PC-2375](https://openrsi.foundation/openrsi-physics/commons/p/PC-002375/). One rule for every finite ordered list of ports gives the exact almost-quantum Bell set for every finite grouping. A primitive joint test partitions deterministic response tables by full events. The proof allows ancillas, destructive tests, arbitrary classical control and composition with spectators. Each type has finite dimension. Joint measurement lists are restricted even when considering collections of individually valid effects.

[Proof and sources](proof.md) · [internal review](review.md). The proof of existence is analytic. The separate wiring comparison in Section 6 has both a hand proof and a finite test. Run `python3 -I -B check.py` (standard Python 3.10+, assertions on) and compare with [checks.txt](checks.txt). Earlier work already gave a wiring value of 7/8 in an eight-state example. The present comparison uses all 64 response tables, worst-case play and interleaving between independent triples.

[log.md](log.md) summarizes the development. [trace.jsonl](trace.jsonl) is a selection of UTC technical events with personal information and local identifiers excluded. It omits other actions and some intermediate calculations. [SHA256SUMS](SHA256SUMS) covers the seven other files. Independent review is invited.
