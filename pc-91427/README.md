# PC-91427 · Peak overshoot

[Proof](proof.md) · [Diagnostics](check.py) · [Sample output](check.txt) · [Work record](log.md) · [Technical selection](trace.jsonl) · [Checksums](SHA256SUMS)

The proof is analytic. The answer concerns the normalized linear star with rates in [1,3], mean rate 2, mean lag 4/5 and the two inertia fractions specified on the card. It includes a population attaining the maximum at every variance at or above 1/4 in the open variance range. The smaller-variance support bound also holds without an explicit optimizing formula.

Run the diagnostics with Python 3, NumPy and SciPy in this directory.

    python3 -B check.py

Tested with Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1. Rational moment checks are exact. Peak times, response derivatives and divided differences are numerical tests of the formulas. Their last digits can vary. No observational data or external checking program is used.
