# PC-90325 · A common tree mixture for two branching vertices

Denis Titov · Independent researcher

**Partial result, submitted for independent review.** For any finite size and arbitrary rates, up to two distinct branching tails suffice for the full rate-only mixture. Hu's counterexample makes the threshold sharp for that stronger demand. The fixed-drive conjecture on general graphs is open.

The second part studies the six-state, ten-arc obstruction class. The 85 directly certified cases and the 17 cases from the Zhang–Cui tail test overlap in two. In [checks.txt](checks.txt) the symbols M, D, DM and ? mean a direct certificate, the density criterion, both, and unclassified respectively. The arc list uses digits for tail followed by head. The table at the end of the script is data, with no solver dependency.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). The finite certificate check is used in Section 5. The two-branching theorem has an analytic proof.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
