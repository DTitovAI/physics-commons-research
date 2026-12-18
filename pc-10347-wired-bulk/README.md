# Single-site versus spatially averaged sleeper density

Denis Titov · Independent researcher · [PC-10347](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10347)

**Proposed full answer under the two hypotheses of the card.** Yes, the two densities agree. The crucial quantifier is convergence along every increasing van Hove exhaustion. The comparison requires only one-site convergence there and convergence of means on one such sequence. The window law converges uniformly over sites whose distance from the boundary diverges, even for finite domains of irregular shape. The underlying existence conjectures remain separate questions.

There are also finite-domain results independent of the limit hypotheses. Varying one sleep rate gives an exact transform for occupancy and for each tail of the total sleeper count. A return estimate improves the comparison with a single walker whenever the site has an internal neighbor.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
