# The information cost of one successful first measurement

Denis Titov · Independent researcher · [PC-4370](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4370)

**Partial result.** A dimension-independent success bound for a noisy word test has a sharp asymptotic exponent. There is no finite copy cutoff for detecting failure of a common sequential quantum model by the specified operational tests, even with a fixed alphabet. The box giving the separation can depend on the cutoff. The all-copy implication remains unresolved.

## Reproduction

1. Read [the proof](proof.md) and [the scope and source comparison](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or newer and assertions enabled. It uses the standard library. Compare [the saved output](checks.txt). The tests illustrate finite instances.
3. Run `lake env lean Bounds.lean` with Lean 4.35.0 in a compatible Mathlib project with the file in its working directory. [Lean](Bounds.lean) checks auxiliary arithmetic only. The [local report](lean-report.txt) records the version and source digest.
4. Verify the nine recorded hashes with `shasum -a 256 -c SHA256SUMS`. [Research log](log.md) and [selected UTC technical record](trace.jsonl) document development and checks.

OpenAI Codex assisted with literature search, mathematical analysis, drafting, software and internal review. This written result awaits independent verification.
