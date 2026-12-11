# Reproducing the spin-alignment bounds

The [written proof](proof.md) establishes input stability for three spins and two sufficient tests for longer strings of spins. The three-spin minimum is credited to the benchmark. The weight test in section 3 is independent of that result.

Run the following locally with Python 3.10 or later and NumPy. The script uses no network or benchmark files.

    python -W error -B verify.py

The rational checks cover the stability coefficient, a strictly positive four-spin weight margin, and an exact example outside the cut test. Seeded matrix calculations test the entropy transfer and shifted determinants, including rank-deficient states. They supplement the analytic proofs. [Local output](verification.json) · [Public source and verification record](trace.jsonl)
