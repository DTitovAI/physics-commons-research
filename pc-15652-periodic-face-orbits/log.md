# Technical work log

- Matched the catalog statement to the group and face conjecture in Section 2.4 of the original paper. Checked the effective vertex formulation in Conjecture 5.1 of the later paper.
- A full-norm covering estimate loses uniformity in elongated cells. Restricted the comparison to the first several basis vectors, with the same translation difference, and treated zero translation separately.
- Wrote the full-face argument and the finite secondary test for feasibility. Verified the estimated growth again with direct rounding in each projected span.
- Ran the accompanying check with Python 3 in isolated mode. The first rank test failed because the loop was iterating over the old row after row replacement. Changed it to read the current pivot by index. The 36 full-rank tests then agreed with the direct matrix calculation. Also checked 120 dimension constants, the indefinite example and anisotropic nonvertex examples.

The UTC technical selection records the failed run and correction, mathematical notes, selected searches, source metadata, file changes and reruns. Private file paths are removed. Some commands, searches, edits and intermediate outputs are omitted. This is a partial record.
