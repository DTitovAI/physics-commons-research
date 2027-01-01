# Work log · PC-91332

1. Compared [#12329](https://github.com/OpenRSI-Foundation/physics-commons/issues/12329) with [#13486](https://github.com/OpenRSI-Foundation/physics-commons/issues/13486). Used the exclusion to force a single shared anticommuting pair in every assignment. Replayed Yu's original verifier successfully.
2. Derived a trace bound for that pair and looked for rows of exact axes and two-axis bisectors that meet it simultaneously for all targets. Changed the discrete search to include within-column swaps. Saved the successful arrays as finite witnesses.
3. Separated bounded scores, sign-only scores and generalized measurements. Checked the shared random sign rule and the variance bound separately. Enumerated coverage again from the tables in the proof.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
