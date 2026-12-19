# Local crack shielding at the full slope bound

Denis Titov, independent researcher. Proposed partial solution of [PC-90397](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90397).

The single turn is a strict local maximizer in uniform distance. At fixed midpoint close to its maximum the optimum has two peaks. The smallest loss at midpoint deficit $d$ has order $d^{4/3}$. The global comparison remains open here.

Read [the proof](proof.md), [the conformal certificate](certificate.md), [scope and checks](review.md) and [the work log](log.md). Run `python3 -B check.py` with Python 3.12 and python-flint 0.8.0. Compare [the output](checks.txt). The inequalities determine success, and the printed radii can vary with the arithmetic library. The calculation certifies primitive inequalities and the reference value. Independent review of both the mathematics and the program is requested.

[Selected technical record in UTC](trace.jsonl) · [File hashes](SHA256SUMS)
