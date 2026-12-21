# PC-90514 · Component and cover criteria

[Proof](proof.md) · [scope and prior work](review.md) · [development](log.md) · [selected technical events](trace.jsonl).

Run `python3 -B check.py` using the Python 3.9+ standard library with assertions enabled, and compare with [checks.txt](checks.txt). Check integrity with `shasum -a 256 -c SHA256SUMS`.

The script enumerates connected interior graphs up to order four, all allowed incidences and all colorings, then verifies the inequalities in Section 5. It restores the permutations of the four terminals before reducing identical vectors. The reductions, the earlier finite theorem and real-weight extensions require the accompanying mathematical argument.
