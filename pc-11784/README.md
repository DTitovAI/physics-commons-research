# PC-11784 · At most one more landing filament than singular values at a wandering point

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011784/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** No. Any finite selection of $k\ge3$ distinct such addresses landing together forces at least $k-1$ distinct singular values. I use the wandering portrait of Benini and Rempe. In a finite alphabet, an image sector free of singular values lifts by a single inverse branch across its two boundary filaments. If the preceding angular gap were wider than one digit interval it would contain two lifts of the same escaping point. Thus new short gaps force singular values. A record count, including the possibility of a jump to $k-1$ short gaps, produces disjoint sectors containing them.

The argument permits filaments that are not arcs. For the Kiwi comparison I consulted indexed passages and the citation in Benini and Rempe. The publisher PDF was unavailable. The counting argument is included in full and uses no theorem from that paper as a premise.

## Sources

[Benini and Rempe, §§2, 4, 7, 12–13, including the question at the end of §12](https://arxiv.org/pdf/1711.10780) · [Alhabib and Rempe-Gillen, Theorem 6.13](https://arxiv.org/pdf/1506.05347#page=23) · [Jan Kiwi, Wandering orbit portraits, §4](https://doi.org/10.1090/S0002-9947-01-02896-3)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). One check treats order-preserving shifts and the appearance of short gaps. The other enumerates unlinked polygons on finite grids and tests nested jumps. The covering and topological arguments are analytic.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.
