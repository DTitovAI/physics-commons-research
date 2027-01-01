# Work log · PC-90990

1. Compared the proposal [#8903](https://github.com/OpenRSI-Foundation/physics-commons/issues/8903), Zhang and Cui's paper and the small-coupling construction [#9589](https://github.com/OpenRSI-Foundation/physics-commons/issues/9589). Kept the coupling positive and fixed, and compared the two terms of the parent-score identity.
2. Derived an ordinary-time intensity limit with a truncation in the estimates only. Used event sampling along the ancestral path and backward-gap weighting at rare cuts.
3. Extended the cutoff margins from a trial branching ratio to the full open interval. Checked the scalar coefficients with rational arithmetic. A separate finite-parameter calculation led to identity (13). Fixed a print statement and removed an unrelated local diagnostic before the successful standalone rerun.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
