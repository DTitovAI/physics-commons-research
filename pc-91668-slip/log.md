# Work log · PC-91668

I compared the statement in [#17723](https://github.com/OpenRSI-Foundation/physics-commons/issues/17723) with Remark 2.3, §7 and §8(3) in [#17811](https://github.com/OpenRSI-Foundation/physics-commons/issues/17811). The maximum-only lower problem calls for local energy estimates. In the mixed problem an arbitrarily wide weak heat shear already supplies the final energy.

I tested the divergence condition along the eigenvector of largest production against a clipped primitive of a strip indicator. This bounds alignment in the strip, while reduced shear controls its complement. Balancing the two effects suggests the width and oscillatory phase in §2. I checked the deficit against explicit stream functions. I used the periodized heat operators and a far-field pressure subtraction to keep all periods admissible. Bounded short-interval comparison avoids a continuity assumption on the global maximum.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
