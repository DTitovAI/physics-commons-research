# PC-5418 · uniqueness at double sphere zeros

[Proof](proof.md) · [Internal review](log.md) · [Checks](check_output.txt) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5418)

Partial result. The proof covers $k=2$ in all $d\ge8$. It also permits distinct nonuniform squared-radius grids with reciprocal gap bounds and nonradial functions with double zeros on full spheres. No computer calculation is needed for the proof.

To repeat the supporting tests use Python 3.9 or later from this directory, assertions enabled.

    python3 -I -B check.py
    python3 -I -B crosscheck.py

The first script checks the powers and multipliers using rational numbers. The second tests explicit Gaussian pairs including complex linear combinations, using floating point. These are diagnostics only. The catalog specifies expert verification.

The selected technical events in trace.jsonl include UTC metadata for the problem, working notes, proof snapshots and local test inputs and outputs. The record omits some searches, attempts, commands, edits and intermediate output. SHA256SUMS covers the other files.
