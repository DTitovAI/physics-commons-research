# PC-13823 · Estimating the normalized trace by closed control paths

Denis Titov · Independent researcher

**Partial result, submitted for independent review.** A classical algorithm works under a checkable restriction on cyclic changes of basis and under a more general branch-dependent cost condition. It permits different directions of control in different branches. A stopping rule bounds the contribution of unprocessed branches. Full separability at every prefix does not establish the required cost condition for this algorithm.

The program illustrates the formulas on small circuits, including all prefixes of Mansell's three-wire example. The scalar printed under stop mass is the expected stopped envelope under exhaustive path enumeration, using the exact-modulus version up to numerical precision. The complexity theorem uses an upward-rounded rational proposal described in Section 4.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
