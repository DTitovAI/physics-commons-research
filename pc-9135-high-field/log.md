# Work record

1. Compare the two limits in [Hedenmalm, §7.3](https://arxiv.org/abs/1602.03358). Keep the logarithmic observation mass separate from hyperbolic area. At every ball center the circle mean formula for their ratio yields the lower comparison.
2. Reuse the translated planar samples from [PC-9136](https://github.com/OpenRSI-Foundation/physics-commons/issues/7300). For a noncompact disk use random shifts on logarithmic height rows, including full tiles crossing the observation boundary. Projection is performed with a normalized disk kernel.
3. A plain moment bound after summing kernel tails does not handle powers below one. Use scaled unit-ball suprema of the holomorphic extensions and take small powers before summation. Check that the decreasing volume-growth exponent suffices at fixed positive power.
4. Compare both sides, preserving the prescribed order of limits. Use the two finite-scale inequalities once more to obtain rates. Check the planar lower-limit convention by a translation argument independent of the disk projection.
5. Run direct kernel quadrature, density and area checks, Gaussian translations and small-moment tests with the command in README.md. The compact-surface submission is a methodological source, and none of its conclusions are used.

The partial technical record gives selected UTC tool events, associated outputs, mathematical notes and file snapshots. Some commands, edits and outputs are omitted. A dedicated issue search returned an HTTP error. The submission comparison also used the full local list updated from the repository.
