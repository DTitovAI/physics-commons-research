# PC-90520 · Which equality codes exist?

Read [proof.md](proof.md) for the classification, [review.md](review.md) for its relationship to #4492, and [log.md](log.md) with [trace.jsonl](trace.jsonl) for development.

Run `python3 -B check.py` with Python 3.9+ and assertions enabled. Expected output is in [checks.txt](checks.txt). Verify with `shasum -a 256 -c SHA256SUMS`. Only integer arithmetic and the standard library are used.

Four length-nine instances test the cubic case. Finite evaluation nodes are 0 through 7 with the ninth point at infinity. Over the field of eight elements these labels name polynomial-basis elements. The test checks the radical and relative distance from physical matrices and exhausts all ordered bases of the two-dimensional logical space. The checks do not certify the universal proof.
