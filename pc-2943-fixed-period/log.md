# PC-2943 work log

13 December 2026, UTC. Interactive AI-assisted written research. See the [guide](README.md) for citations and reproduction commands.

- Checked the public catalog, open and closed Physics Commons issues and related sources. The source of the fixed-period question is Section 2.1 of Canestrari, Liverani and Olla. Compared the roles of averaged propagation, flipping noise and deterministic phase transfer.
- Worked in square-root spring coordinates. A direct generator comparison loses an error proportional to elapsed time. Kept the centered phase contribution by block elimination at temporal multiplier one. Used the energy row to cancel the zeroth spatial mode exactly.
- Wrote the two common calculations before the fixed-period proof. Separated the projection on phase densities from the projection on energy. The former has a gap independent of ring size in moving product coordinates. The latter needs pinning and a uniform inverse on the relative-coordinate complement.
- Checked the size limit by finite convolution range, finite polynomial degree and finite geometric sums before removing truncation. The physical estimate uses only grid frequencies. Reflection of an actual point-source evolution verifies reality of the limiting coefficient.
- The first Lean build used an unavailable Mathlib import. Updated imports, removed an unused hypothesis and reran successfully. Five auxiliary lemmas compiled.
- The mode tests passed on 56 modes and eight curvatures. The phase-label test passed 36 direct comparisons. The doubling-map experiment recovered the exact lag-one contribution 1/4 and a half variance of 9/16. The finite generator error decreased at all four step choices.
- The anonymous formal task and test instruction requests required authentication. This submission is based on the public mathematical statement. There is no full formal proof to score. The [technical selection](trace.jsonl) records the public-source checks, file construction and local tests using UTC and relative paths. Local identifiers have been removed.
