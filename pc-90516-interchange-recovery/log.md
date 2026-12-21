# Development record · PC-90516

21 December 2026, UTC. The [technical selection](trace.jsonl) contains time-stamped checkpoints, source identifiers, selected versions and test outputs. The following order partly summarizes earlier steps.

1. Compared Shapiro's question to the submission about matching all moments up to any fixed order. Changed focus to multiplicities in the full spectrum.
2. First considered hook dimensions at prime order. Replaced the representation-by-representation reduction with a commuting cycle on a spectral subspace. Checked the known full-cycle formula and proved the trace identity directly for spectral interpolation.
3. At prime powers repeated entries can move to larger exponents. The prime proof alone fails. Used the known lowest gap, the upper endpoint and the total count to resolve the possible tie. Recorded a formal ambiguity outside this test.
4. For arbitrary order used the complementary graph in tensor powers. The level bound reaches equality at the upper endpoint. Tested a graph where multiplicity at that endpoint contains a second sector. Count only the open interval and use the ordinary trace deficit.
5. Ran `python3 -B check.py`. Direct group calculations included the six-vertex endpoint graph with twelve triangles and the eight-vertex carry to exponent 32. Then added independent Young branching computations through order 27 and repeated the checks. [Results](checks.txt).

The selection is incomplete. It omits some searches, exploratory calculations, intermediate edits and session context. File times identify versions only. This is an internal verification record.

Added an exact polynomial check for every connected graph of order five up to isomorphism. This includes nine classes with nonintegral ordinary spectrum. No numerical eigenvalue grouping was used.
