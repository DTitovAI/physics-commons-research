# Development record · Problem 80

14 December 2026 UTC. [Technical selection](actions.jsonl) with source lookups, normalized mathematical tests, edits, commands and results. The selected records document the local development; event times for written summaries mark their recording. Local paths are removed where indicated. Earlier versions in the event file include preliminary attempts. Use [proof.md](proof.md) for the final argument.

1. The rank-three hypothesis supplies a missing direction but alone did not fix the optical split. Instead impose a certain Bell label, use its zero cross moments, and test the top joint degree of two detector variables. Extending the pair test to a third variable and a silent count forces the two auxiliary possibilities.
2. Use the Gram accounting of #857 on the lower-rank port. For the unrestricted port, equality in its spin count would require both oppositely repeated records to have zero spin. They cannot when the two rows are independent.
3. Separate the two-plus-two interference by the position of the Bell basis relative to the coordinate axes. A centered indicator suffices in one case. In the other case the opposite-ratio sum is coupled to a four-photon count tail. The test uses a two-mode Gram compression and the difference of the third and fourth binomial moments. A grid suggested strictness at high overlap.
4. An initial endpoint estimate with margin $(2-v-z)/8$ was too strong for the polynomial reduction. The margin $(2-v-z)/12$ passed Lean 4.35.0 with Mathlib. The auxiliary lemma is the only part formalized.
5. The exact optical tests include a negative design check. An initial high-overlap construction had a disconnected first-qubit projector and triggered the connectivity assertion. Mixing the small residual amplitudes with a second pair of rows gave connected ten-mode examples, including a rotated basis. The final test includes 10 rank-three cases, one rank-two reference and 184 detector subsets for the count identity.

Commands for a replay are in [README.md](README.md). The examples cannot establish the theorem by themselves.
