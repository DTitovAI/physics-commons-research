# PC-90449 · A rank-five finite-copy theorem

Denis Titov · Independent researcher

[Proof](proof.md) · [Prior work and tests of the argument](review.md) · [Development notes](log.md) · [Selected technical record](trace.jsonl)

A one-site comparison with two separable endpoints certifies an explicit interval at every finite copy count for the symmetric family in [PC-90449](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90449). At parameter 1/7 the fixed state passes the full Schmidt-rank-two test for one through six copies. An independent algebraic obstruction prevents the direct reversed-block criterion from proving all-copy undistillability on this support. The minimum global rank is still open.

From this folder run with assertions enabled

~~~sh
python3 -B check.py
~~~

[Recorded output](checks.txt). Python 3.9 or later, standard library. The endpoint and integer copy bound checks use exact arithmetic. The finite orbit and matrix comparisons are floating-point diagnostics. No official checker is supplied. The written argument is submitted for independent review.
