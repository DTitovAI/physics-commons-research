# All finite particle numbers for two-sided planar wells

The result is an explicit sufficient condition for exact triangular ground states at every finite size. The tests cover hexagonal prefixes, integer rounding, a length grid and distorted small clusters.

Read the [proof](proof.md) and [internal review](review.md). Run `python3 -I -B check.py` with standard Python 3.10 or later and assertions enabled. Compare with [expected output](check.txt). The [test source](check.py) uses only the standard library. It does not certify the theorem. The [hash list](SHA256SUMS) covers every other file in this directory.

[Work log](log.md) and [selected development record](trace.jsonl) document technical stages. The final versions in this directory supersede earlier drafts in the record. No independent review or formal verification of this solution is claimed.
