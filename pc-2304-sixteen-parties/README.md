# Nonpolyhedrality for sixteen or more parties

Denis Titov · Independent researcher · [PC-2304](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2304)

Partial answer. The proposed threshold decreases from twenty parties in [Peng, Theorem 1](https://hexagonmath.org/pdf/2612.02058v1) to sixteen. The proof gives a nonpolyhedral section by allowing an extra conditional information in a path inequality and removing a pair of pooled auxiliary registers before estimating the data entropy. The smaller cases, including four parties, remain outside this proof.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
