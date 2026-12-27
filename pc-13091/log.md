# Work log · PC-13091

27 December 2026 UTC. The problem card lists 1984 and expert review. This is a partial answer.

* Compared the catalog and prior submission index with the article sources. The first unhandled order in the general reference [arXiv:2612.41381v1](https://arxiv.org/abs/2612.41381v1) is 34. Its Section 9 forces a hypothetical failure at that order into the maximal first-space degree 17 case. The earlier small-order target on the card was already covered.
* Examined the trace argument of Section 7. A dimension estimate for one-sided images did not give the target. Tried highest-degree interpolation on two spectra. That approach required a product of highest powers to survive modulo shorter products, which was not established.
* Used two rank-two spectral projectors instead. Their combined cost leaves two letters in the rank test. In a frame at the active source these give row equations with distinct weights. First considered quaternionic blocks, then used the linear adjugate over the complex numbers. This gives the graph condition, including skew nullity one.
* Tested graph pruning against complete cores and multiple shortest paths. The four-cycle in the checks shows why a path sum needs a noncancellation condition. Built generating examples by transporting matrix blocks to the center of a star.
* Removed adjugate symmetry for a local obstruction using the earlier degree theorem and differentiation. Checked the variant with a dense outside subgraph and a modified reverse block. Constructed a generating dense pair where two skew solutions defeat the one-branch inference. Full solution for arbitrary generating sets remains open here.
* Ran `python3 -I -B check.py` and `python3 -I -B crosscheck.py` as the examples developed. Rational tests give nullities 0, 1 and 3. Direct reduction modulo 101 certified full spans in degrees 33, 31, 31 and 30 respectively for the four size-34 runs. See [checks.txt](checks.txt) for all final outputs.
* Compared the problem number and related phrases with the local index refreshed at 23:47 UTC and the two site lists of results. No earlier matching submission was located. This search does not establish priority.

[Technical record](trace.jsonl) contains selected timestamped retrieval data, technical notes, draft snapshots and local code runs. It is partial. Some searches, intermediate steps, edits, commands and outputs are omitted. Local environment identifiers are excluded.
