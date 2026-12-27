# Work log · 26 December 2026 UTC

[Technical selection](trace.jsonl) includes selected searches, retrievals, intermediate research notes, drafts and test runs. Some commands, searches, attempts and intermediate outputs are omitted. Personal data and local environment identifiers are excluded.

1. Compared the public problem with Brasco's Open problem 1 and Colbrook's partial estimates. Searched for fixed-exponent solutions and numerical bounds. No submission keyed to this problem was found in the comparison of the index and open and closed issue texts.
2. A direct bounded-box grid would require control of eccentricity. Switched to the reciprocal embedding norm and translated tents. Concavity of the $p/q$ power permits localization for the required exponents.
3. Tested recovery via piecewise affine interpolation. To prevent different gradient components from incurring a nonvanishing factor, smooth first and remove the short translations before using the vector norm. Radial averaging makes the smoothing error explicit even for the supremum norm.
4. Discretized the values with a fixed integer library, included flat site hulls, and derived both sharpness inequalities and the a priori error for the inverse power. Checked the extremal cases in the [internal review](review.md).
5. Ran `python3 -I -B pc-7513/check.py` from the source parent. The finite sublists have 80, 80, 255 and 255 tables. The independent axial-energy identity was used at $p=2$. Also tested 500 instances of the width estimate. These sublist ratios do not evaluate the full series.

## Scope revision

Rechecked the first-order array count and the order at which the certified width first improves on the elementary interval. Limited the result to uniform two-sided approximation. Reproduced the prior finite checks and ran the additional checks with `python3 -I -B check.py`. Earlier snapshots in the technical selection describe work in progress. The present proof and README define the revised claim.
