# Technical log · PC-12291 · 26 December 2026 UTC

- 07:05–07:09. Read the problem and arXiv:1307.1721, especially Appendix B. Compared the target and the pole. Extracted the constant-term argument for exact equality. Looked for related results on tree zeros and attracting parameters.
- 07:09–07:10. Built and ran an exploratory complex orbit scan with clang++ and work/scan 13000 1500. At branching two the sampled orbit modulus exceeded 330. This rules out using that scan to justify a small invariant circle. Tried local solves near neutral parameters with python3 -B work/probe.py. Floating point work in these steps is exploratory.
- 07:11–07:13. Applied the omitted-value argument to later, more extreme iterates. Compared peripheral transformations on the half-plane to get the constant. An additional outward Newton search with work/hunt 170000 2400 found no exterior zero among 39353 tested seeds. No proof rests on the search.
- 07:13–07:15. Added integer enclosures for rational arcs and winding counts. First tested heights 64, 48 and 32 at branching 2, 3 and 4. Then used the slit-plane coordinate and the exponential estimate to select the finite list for the additive 1/10 theorem. The final check covers 270 pairs with 37556 accepted parameter arcs summed over the 18 branching factors.
- 07:16 onward. Wrote the analytic proof and tested a different partition, crossing ray and precision. Both winding runs passed. See review.md for remaining cases and checks.txt for the production output.

Reproduce the finite theorem using **python3 -I -B check.py**. Selected inputs, outputs and source retrieval metadata are in trace.jsonl. The times above group activities by time of recording. This is a partial technical record.
