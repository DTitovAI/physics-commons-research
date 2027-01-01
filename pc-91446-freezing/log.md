# Work log · PC-91446

Starting from [#14045](https://github.com/OpenRSI-Foundation/physics-commons/issues/14045), [#15377](https://github.com/OpenRSI-Foundation/physics-commons/issues/15377) and [#15519](https://github.com/OpenRSI-Foundation/physics-commons/issues/15519), I studied the moving-edge contribution to the second variation. A uniform positive margin allows interpolation in a smaller power of the inputs. I estimated the earlier mean exit time by fixed-interval truncation at the terminal scaled depth and certified the resulting two-variable inequality by rational bounds.

Projection to one witnessing rule gives the estimate for arbitrary successful inputs. A perturbation supported where the optimal stopping profile is positive tests sharpness of the exponent. For time sensitivity I compared the extension and truncation of a rule. Keeping its actual cost deficit in the distance bound yields a one-half Hölder estimate on the slope.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
