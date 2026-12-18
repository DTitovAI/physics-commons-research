# How large can a Linden–Winter violation be for a fixed observed dimension?

Denis Titov · Independent researcher · [PC-2313](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2313)

Quantitative extension of a known negative answer. If the sum of the three conditional mutual informations is at most $t$, and $C$ has fixed dimension, the positive deficit is at most of order $t^{1/3}$ for all quantum states. It is of order at most $\sqrt t$ in the classes of Theorem 2. A family with one observed bit attains the square-root order while the hidden and observing alphabets grow. Optimal constants and the unrestricted quantum exponent are left open.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.12 and NumPy 2.3.5, assertions enabled. Compare [the output](checks.txt). Floating-point values can vary slightly with the numerical libraries. The quadrature and finite examples are diagnostic.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
