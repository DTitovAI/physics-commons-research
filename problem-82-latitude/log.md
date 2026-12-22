# Development record for Problem 82

2026-12-22 UTC. Selected steps. The preliminary files in trace.jsonl are exploratory, including failed or unproved approaches. The mathematical claims are confined to proof.md.

* 19:21–19:22. Wrote the probabilities in a two-scale chart around the Schmidt poles. Tried 55 finite setting menus using a numerical local LP (search.py, lp.txt). Across the five groups the largest reported marginal scale was approximately 1.499001. This exploratory optimization does not certify a threshold. The total-mass inequality alone at an optimized marginal scale does not prove that the scale can be changed to the target with that particular ensemble.
* 19:25–19:28. Tested whether a reduction to coinciding or opposite rows could treat all three-input menus. The shared bias construction did not yield a proof. The searches in bias.py and the early sign-pattern notes concern this discarded approach.
* 19:29–19:30. Fixed a latitude on Alice only. Isolated the varying cosine, computed the two conclusive capacities and tried a common population with idle Bob outputs. The remaining table has Alice rows whose masses are independent of the direction at Bob. Filled the two small-inclination and large-inclination regimes separately.
* 19:33. Ran the official checker on the independent calibration. Wrote the analytic allocation, then used a slightly thinned rejection rule so its bookkeeping uses exactly 7/11. This replaces the original d = pi/2 - 1 sketch by d = 4/7.
* 19:38–19:41. Compressed a purification into the same two-dimensional Bob input for all his settings. Tested 8,352 exact parameter triples and compared 17,280 direct Born entries with the compressed description. A high-latitude column at r = 3/4 and k = 9/10 blocks this particular construction. The varying-latitude problem remains.
* 19:42. Removed terms in transient copies of the mass tests. Omitting a single-erasure or double-erasure contribution made the checks fail.

## Reproduction

From this folder run `python3 -I -B verify.py`, `python3 -I -B independent.py` and the official `python3 -I -B path/to/tests/check.py submission`. The development search used Python with NumPy and SciPy. The archived search.py and bias.py snapshots can be run separately as numerical diagnostics. The proof and its checks require neither dependency. The original calibration verdict is stored in check_output.txt. See review.md for the exact gap formula and source scope.
