# Reproducing the thermal crossing diagram

Start with [proof.md](proof.md). [review.md](review.md) identifies the changes relative to the two earlier versions of the physical construction. Use Python 3 with its standard library. Run `python3 -I -B check.py` and compare to [checks.txt](checks.txt). No downloads or data files are needed.

The certificate expands the two-variable sign tests, checks auxiliary logarithm bounds, and brackets the threshold and asymptotic coefficient by rational arithmetic. The 100 small boxes are a redundant test on the narrower initial search interval. The last two lines report numerical tests, separate from the certificate. The closed-form evolution, monotonicity argument and uniform asymptotics still require mathematical review. There is no official automatic checker for this question.

[Technical notes](log.md) · [Technical selection](trace.jsonl) · [SHA-256](SHA256SUMS).
