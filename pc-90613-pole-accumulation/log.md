# PC-90613 · Technical log

## Work on 22 December 2026 UTC

- 2026-12-22T21:35:42Z · selection. PC-90613, proposal 4771 by Huai-Ming Yu. No numbered predecessor in the public snapshot. Examine a fixed spherical channel and a large inverse-square-root parameter near the pole.
- 2026-12-22T21:36:45Z · outline. Fixed angular channel and analytic Robin matching.
- 2026-12-22T21:37:31Z · angular uniformity. Replacing the free sine by a variable phase resolves distinctness between growing angular channels.
- 2026-12-22T21:38:12Z · proof. The ball Dirichlet obstruction is absent. Fixed modes give the requested accumulation and the uniform angular estimate gives an annular count.
- 2026-12-22T21:44:34Z · radial shooting. Ran python3 -I -B check.py in pc-90613. Direct integration in physical radius across three fixed cloaks and two dimensions. These checks are illustrative.
- 2026-12-22T21:46:42Z · review. An independent boundary Green-function homotopy recovers accumulation in the radial mode. Verified angular separation, ball regularity, inverse branch and weak traces.
- 2026-12-22T21:47:16Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Drude–Lorentz, optical cloak, transmission eigenvalues, Hovsepyan, pole accumulation and arXiv:2304.09461. [The acoustic cloak design proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1281) and [the radial scattering submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/4073) have different targets. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Checked possible division by zero in the ball, sign and scale of the boundary derivative, duplicate roots on opposite square-root branches, loss of uniformity with angular degree, and an alternative contour count.

Final reproduction commands in this folder, with Python 3.9.6 and the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

An internal Green-function argument independently recovers accumulation at fixed degree. Direct floating-point shooting in the original radial equation gave 18 consistent sample checks, with no numerical premise in the proof.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
