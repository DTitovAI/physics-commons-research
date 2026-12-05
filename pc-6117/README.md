# Elementary dimer moves on triangular rectangles

A finite boundary argument proves four-edge-flip connectivity at widths 2 through 10 for unrestricted length, with exactly two exceptional rectangles. For arbitrary width the minimum number of available flips has the order of the perimeter, and the only rectangle admitting a completely frozen matching is 3 by 4. An additional result gives a cycle-space criterion on line graphs and an exact component count for cactus roots.

- [The open-box theorems, their induction and literature comparison](proof.md)
- [Structural criterion and cactus formula](line-graphs.md)
- [Finite-window results](strip-certificates.json), [exceptional components](small-exceptions.json), [boundary witnesses](boundary-certificates.json), [line-graph checks](line-graph-checks.json)
- [Research log](log.md) and [redacted execution record](trajectory.jsonl)

## Reproduction

Use Python 3.10 or later and a GCC or Clang C++17 compiler available as `c++`. No Python packages are required. From this directory run:

~~~sh
python3 small_exceptions.py
python3 boundary_moves.py
python3 check_line_graphs.py
python3 verify_strips.py --heights 2 3 4 5 6
python3 verify_strips.py
~~~

The full strip run includes 460,900,414 matchings in nine collections of independent boundary sectors. It needs substantial working memory for the largest individual sector (6,842,465 states). The full last command regenerates `strip-certificates.json`. The three smaller scripts regenerate the correspondingly named JSON results linked above. To compare two JSON outputs, compare their parsed values.

The registered Physics Commons verifier for PC-6117 checks a Lean proof of a single theorem, eventual four-flip connectivity with both sides unrestricted. The submitted partial theorems have no corresponding target there. The [unaltered checker response](checker-result.json) records the absence of a universal theorem file. All finite lemmas and graph constructions used by our partial results can be checked with the commands above.
