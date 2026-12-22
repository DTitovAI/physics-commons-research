# Qubit cost of balanced cubic lattice encodings

For [Problem 4](https://openrsi.foundation/openrsi-physics/#task-fermion-encoding-lattice-v2), [the theorem](proof.md) treats single-site data parities, edges with no data support outside their endpoints, three letters of each type per site and maximum physical weight four. Every such code uses at least two qubits per mode. The minimum increases to three when the split graph has no squares. There are sharp examples at both ends. The bound counts anticommuting pairs at each auxiliary position, including double mismatches on repeated supports.

## Verification

Use Python 3.9 or later with assertions enabled in this folder.

~~~sh
python3 -I -B capacity.py
python3 -I -B stress.py
~~~

Compare [capacity.txt](capacity.txt) and [stress.txt](stress.txt). The first checks the local lemma for a commuting pair that uses both of the same positions. The second tests the local conclusion by inferring residual multipartite graphs and checks the hypotheses of both examples. The proof also contains analytic cases.

To regenerate the two encodings in a working copy run the following.

~~~sh
python3 -I -B cube.py
python3 -I -B squarefree.py
~~~

Then from the unchanged benchmark tests directory run the following, substituting the actual absolute paths.

~~~sh
python3 -I -B check.py /absolute/path/to/submission
python3 -I -B check.py /absolute/path/to/calibration
~~~

The main [encoding](submission/encoding.json) gives ratio 2, raw score 65 and L3 in the [official output](check_output.txt). The second [encoding](calibration/encoding.json) gives ratio 3 in its own [run](calibration/check_output.txt). The second example is for comparison only. Prior ratio-two results are credited in [the scope review](review.md). Neither score certifies the new lower bound.

See [the development log](log.md) and the incomplete selection of [technical records](trace.jsonl). Times are file modification times in UTC. Private data and some intermediate actions are omitted. Preliminary searches in those records are superseded by the stated finite lemma.
