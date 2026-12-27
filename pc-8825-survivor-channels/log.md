# PC-8825 · Technical work log

1. Used a protected set of short flights and tested two equal components in series or parallel and an alternating component. Connectivity alone failed.
2. Computed the Jacobian for real collision volume by stationary length and tridiagonal elimination. Separated the two free boundaries. Used positive transfer operators on cyclic classes, retaining the polynomial from one-way ties.
3. Checked that disk labels see both endpoint channel spaces. Verified 25 determinant identities, geometric derivatives and congruent-copy tests with python3 -I -B check.py, see checks.txt.

The [technical selection](trace.jsonl) includes selected search queries from the session export, local source retrieval records, working notes, proof and test snapshots, check commands and outputs in UTC. Some queries, commands, attempts, edits and intermediate outputs are omitted. Working notes can contain tentative or abandoned arguments. The claim and its justification are in [proof.md](proof.md).

## Scope revision

Separated leading access from finite survival. Added the weaker primitive component and compared the rank criterion with no-eclipse coding and previous open-system results. Reproduced the prior finite checks and ran the additional checks with `python3 -I -B check.py`. Earlier snapshots in the technical selection describe work in progress. The present proof and README define the revised claim.
