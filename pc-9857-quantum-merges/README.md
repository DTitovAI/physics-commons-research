# How many Bob outcomes must be kept in a recorded quantum Bell experiment?

[PC-9857](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9857) · Partial result extending [2859](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859).

For any finite Alice alphabet with at least two settings and two or more outcomes at each, the earlier outcome bound for no-signalling data is also sharp for recorded quantum data. One can require every proper Alice input restriction to be local. All single-pair mergers of the first Bob measurement together with the intact second measurement admit one local model. The original two-setting table violates a facet. The proof gives positive margins and a finite dimension bound.

This is a worst-case result about classical processing after a measurement. It places no corresponding minimum on newly designed measurements for a particular state. It does not replace the fixed-operator criterion.

* [Proof](proof.md) · [Prior work and internal checks](review.md) · [Record](log.md)
* [Exact test](check.py) · [Output](checks.txt) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -I -B check.py` in this folder. Only the Python standard library is used. All ranks, matrix inverses and margin bounds in the test use rational arithmetic. The general result is proved analytically. External review is requested.
