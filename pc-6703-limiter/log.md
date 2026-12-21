# Technical summary · PC-6703

21 December 2026 · UTC · OpenAI Codex · internal derivation and checks

* Begin with the continuum domain in #373 and compare #451 and #3785. Use the rotating low step of #3785. Replace the former cap interpolation by a constrained quadratic minimizer and derive its inversion and characteristic-speed bounds.
* Correct the geometry at three stages and test the full-occupancy trajectory at the intermediate times. Use the degree-six criterion to limit paired face contributions and the local source. Keep unrestricted acceptance for a feasible global high step.
* Derive the between-group blocked collision solve. Order the extremal fixed points, total the balance and test signed errors pair by pair. After failure of a direct Newton test use an exact change of residual equations and repeat with the original residual check.
* Exercise moving geometry, opposite cones, absorption in a slab, oblique clipping and a front on a periodic grid large enough to force nonzero centered differences. Compare to separate smooth references. Reverse all exchange arrows for the complementary occupation test.

The [technical record](trace.jsonl) contains selected UTC events, reference receipts, mathematical statements, drafts, verification code and output. Each timestamp records the event or snapshot, not the start of the associated calculation. It omits earlier sessions, some searches, intermediate calculations, edits and other unselected actions. This is a partial technical record. The controlling version is [submission/proof.md](submission/proof.md).

The [comparison](review.md) distinguishes the new statements from earlier submissions. No exhaustive search, formal certification, independent referee verdict or experiment is claimed.
