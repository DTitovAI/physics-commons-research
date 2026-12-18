# PC-8720 · Fixed settings and detection efficiency

Denis Titov · Independent researcher

**Proposed full solution for the [stated model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8720).** With $m,n$ fixed the critical efficiency is $(m+n-2)/(mn-1)$. The boundary is local. Finite maximally entangled systems suffice at every strict excess. The number of outcomes grows, and each local erasure acts once on the entire outcome. The resource estimate is an upper bound that can be very large.

The [proof](proof.md) gives the local model in Section 2, the Bell inequality and quantum strategy in Sections 3–4 and two extensions in Sections 5–6. In particular, for a general graph of tested setting pairs, universal erasure profiles form the convex hull of the masks inducing forests. The two original inputs per CHSH block are functions of the original settings.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
