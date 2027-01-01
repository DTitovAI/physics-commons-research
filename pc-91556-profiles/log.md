# Work log · PC-91556

1. Compared the time regimes in [#13960](https://github.com/OpenRSI-Foundation/physics-commons/issues/13960) and [#15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915) and isolated the fixed-time estimates needed here.
2. Extended the local mass comparison to a whole branch with a uniform error. Used this to force a large derivative in a moving speed band. Repeated the fast length selection with a variable cap.
3. Localized the Remez inequality near a chosen slope. Combined disjoint intervals only, accounting for reflected copies near the endpoints. Derived the shape from the two inverse branches.
4. Tested the amplitude inequality by rational arithmetic. Checked reflection of the dispersion and the Fourier amplitudes on a family with a known turning point.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
