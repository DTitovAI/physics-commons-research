# Work record for PC-1625

1. Read the open card, challenge 557, the posing paper's Plateau obstruction and Kelvin discussion, and the convex comparison. The objective is three-dimensional classical perimeter of one tile.
2. Derived the paired flux bound with radial truncation for finite-volume tiles. It prices contact displacements and shows why nearest-only contacts cannot suffice.
3. Optimized a one-dimensional piecewise linear ansatz for the local replacement. A first profile with nominal gain about 0.007549 entered a horizontal ball. Adjusted the heights near the outside and tested exact distances over each full interval. The valid gain exceeds 0.006914. The construction is an upper bound only.
4. Checked what is needed to transfer the graph argument to measurable minimizers. Used a two-label clearing comparison at a tangency, a volume-penalty estimate at one obstacle and local finiteness by conical blow-up. The coverage test rules out the flat common-neighbor parallelogram as well as the collinear case.
5. Ran `python3 -B check.py` and `python3 -B stress.py`. The first bounds the example between 16.963648 and 16.963649. The second rejects the bad interval starting at 9100, checks 42 long root differences, and counts the full-dimensional cliques through zero for 12, 14 and 18 displacements. Ran `lake env lean Profile.lean` for an alternative exact segment test. Geometric measure theory and optimality have no computational certificate here.

The public package probe returned HTTP 401. [Technical record](trace.jsonl) contains selected dated searches, technical summaries of the geometric steps and profile experiments, draft file writes and local tests. Times are UTC recording times. This is a bounded selection, not a raw session export.
