# Work log · PC-91266

1. Compared the band reduction in [#11327](https://github.com/OpenRSI-Foundation/physics-commons/issues/11327), the revised lower estimate of [#12395](https://github.com/OpenRSI-Foundation/physics-commons/issues/12395) and the variational identity and recovery in [#12458](https://github.com/OpenRSI-Foundation/physics-commons/issues/12458).
2. Integrated the positive half of the derivative measure. This gives the sharp envelope for cumulative mass. A test of the causal contraction converts it into a bound even for signed profiles.
3. Added a zero-mass perturbation to the right of the Abel trial. Checked the tail variation and the Fourier constraint separately. Refined the width and amplitude and checked the two Taylor margins using rational arithmetic.
4. Perturbed at finitely many frequency contacts to test attainment. Closed the lower optimization by compactification, then used strict approximation for the upper algorithm.

OpenAI Codex assisted with research, derivation, writing and checks. The [UTC record](trace.jsonl) combines technical excerpts from the Codex session export with contemporaneous notes, scripts, outputs and proof drafts. It is an incomplete selection. Local identifiers and private details were removed. Use the [final proof](proof.md) and [reproduction instructions](README.md) for review.
