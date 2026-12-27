# PC-10230 · Technical work log

1. Compared all three conditioning times using a fixed symbol word and two free endpoint coordinates. The invariant dimension theorem covers only the invariant measure.
2. Tested the possible loss of dimension in changing slices. A single contraction was insufficient for the distortion budget. Propagating the difference of the secant matrices gives the second factor. Checked a nonlinear crossing with a branch failing a conservative numerical test and log budget averaging.
3. Revisited existence after studying separate boundary weights. Used conditional word probabilities and mixing to get the three limits. Checked strict constants and 96 secants with python3 -I -B check.py, see checks.txt.

The [technical selection](trace.jsonl) includes selected search queries from the session export, local source retrieval records, working notes, proof and test snapshots, check commands and outputs in UTC. Some queries, commands, attempts, edits and intermediate outputs are omitted. Working notes can contain tentative or abandoned arguments. The claim and its justification are in [proof.md](proof.md).

## Scope revision

Checked strict graph bounds in both directions. Withdrew the interpretation of Section 6 as a failure of pointwise bunching and compared the slice argument with classical holonomy theory. Reproduced the prior finite checks and ran the additional checks with `python3 -I -B check.py`. Earlier snapshots in the technical selection describe work in progress. The present proof and README define the revised claim.
