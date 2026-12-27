# YM-C5 · A projected transfer comparison for SU(3)

Denis Titov (DTitovAI) · Independent researcher

**Partial result for [PC-141 / YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/).** On $L\times L\times M$ spatial tori test just zero transverse momentum, zero electric flux and even charge conjugation. A common gap $\delta>0$ there, under the subsequence hypothesis of the theorem, implies a gap of at least $\delta/2$ above the entire stationary space in the direct limit. There is at most one extra odd stationary direction. A static test distinguishes one vacuum from a conjugate pair. Including both charge parities in the projected input guarantees purity.

The periodic time limit comes first, followed by the longitudinal and then transverse limits at fixed coupling. The proof includes a periodic skew variance bound, separation within a single field and a weak-coupling upper bound on the projected threshold. The required positive lower bound at weak coupling is unproved. Both the block and the continuum problem remain open.

* [Proof and source comparisons](proof.md) · [Internal checks](review.md)
* [Work log](log.md) · [Selected technical events in UTC](trace.jsonl)
* [Exact arithmetic tests](check.py) · [Expected output](checks.txt) · [File hashes](SHA256SUMS)

Run from this folder with Python 3.9 or later and no additional packages.

~~~sh
python3 -I -B check.py
~~~

The checks exercise finite identities, signs, multiplicities and countermodels. They do not certify the infinite-volume proof. The event file contains selected retrieval metadata, mathematical records, drafts and finite checks. Some searches, attempts, edits, commands and outputs are omitted. Local environment identifiers and private data are excluded.
