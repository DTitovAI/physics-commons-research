# Why the side lengths matter for stationary sleeper counts

Denis Titov · Independent researcher · [PC-12567](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12567)

**Proposed negative answer to the uniform estimate** for every dimension at least two. The same obstruction holds for independent uniform starts. It permits subvolume variance for cubes, and it leaves the one-dimensional problem open.

One inequality compares the count variances of a cube and an elongated box on the same torus. If adjacent sites are rarely different, the density on the cube fluctuates strongly. Otherwise many disjoint pairs on the box boundary make independent contributions after conditioning on all particle traffic between blocks. In both test families all side lengths tend to infinity and are small compared with the torus.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
