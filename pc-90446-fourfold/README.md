# PC-90446 · Fourfold unbiased measurements

Partial result for [the public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90446). At four outcomes, a real Hadamard pair prevents a fourfold completion of any rank. At powers of two, aligned Walsh–Clifford triples admit no completion. In unrestricted dimension, a witness must have even rank.

Read [the argument](proof.md) and [scope and sources](review.md). Run the following inside this directory with ordinary Python 3 and assertions enabled. No third-party packages are needed.

    python3 -B check.py
    python3 -B products.py

[Local output](checks.txt) · [Development log](log.md) · [Selected technical events](trace.jsonl) · [File hashes](SHA256SUMS). The tests support the proof. Neither the general open question nor the value of the optimum order is settled here.
