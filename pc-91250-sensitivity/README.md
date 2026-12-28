# A sharp sensitivity law for Laplacian fingers and global uniqueness from one billion tips

**Partial result for [PC-91250](https://openrsi.foundation/openrsi-physics/commons/p/PC-091250/).** [Proof](proof.md) §§3–5 reduce the large-size threshold from $10^{48}$ to $10^9$, with convergence of normalized cubic iteration in the comparison set. Section 6 proves that the power in the log-oscillation Lipschitz estimate on that set is sharp. Global uniqueness remains open here for $7\le n<10^9$.

## Internal checks

Run from this directory with Python 3, standard library only.

    python3 -IB check.py
    python3 -IB crosscheck.py

The first checks decimal inequalities with exact rationals. The second checks the polynomial tangent against the interlacing spectrum at equal weights and against a numerical finite difference. [Output](check_output.txt) · [Work log](log.md) · [Manifest](SHA256SUMS)

The optional exploratory programs probe.py and weighted.py can be run in the same way. These floating tests supplied no assumptions for the proof. The [technical record](trace.jsonl) contains selected UTC events, including inputs, calculation results and proof snapshots. Some searches, commands, attempts, edits and intermediate outputs are omitted. This problem is for expert review.
