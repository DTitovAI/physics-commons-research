# Consecutive connectivity on the square lattice

[Proof](proof.md) · [Scope and internal checks](review.md) · [Work log](log.md) · [Selected technical record](trace.jsonl)

Run `python3 -I -B check.py` with Python 3.10 or later, standard library only. Expected output is in [check.txt](check.txt). Verify file hashes with `shasum -a 256 -c SHA256SUMS`.

The tests compare dual contraction with independent searches of primal components on small rectangles. They include single-color examples for interiors of size 3 by 2 and 4 by 1, and all qualifying colored pairs on 3 by 1. The boundary hypotheses, forced mark, grouping weights and numerical range constants are tested. The infinite-volume estimates are written mathematics and require expert review.

The record is a technical selection in UTC. It preserves some superseded files and failed approaches, including an exploratory finite-box program. Use the files in this directory for the claimed result.
