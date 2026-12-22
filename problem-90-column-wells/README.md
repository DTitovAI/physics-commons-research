# Problem 90 · Three-dimensional Lieb-Thirring first moment with the semiclassical coefficient for bent ellipsoidal wells and separated layers

**Partial result.** [Task](https://openrsi.foundation/openrsi-physics/#task-frontier-lieb-thirring-3d) · [Proof](proof.md) · [Checks and scope](review.md) · [Development](log.md)

I obtain the coefficient $1/(15\pi^2)$ for a flat well of depth $M$ with ellipsoidal chord distribution and maximum half-chord times $\sqrt M$ at most 4. In particular the other two semiaxes are unrestricted, and every vertical chord may be translated by a different measurable offset. For several such wells the range is $15/4$ with disjoint empty collars of length $3/\sqrt M$ on each side of each core. A separate pointwise criterion covers arbitrary filled layers through $5/2$ with these collars, and includes a quantitative filling test. The proof keeps the vertical spectral moment in the lift and certifies the average over chords by rational bounds on all contributing branches. At scaled ball radius $9/2$ the same lifted upper estimate exceeds its budget in every direction. This identifies a limit of the proof. The universal inequality remains unresolved here.

The radial Ritz input for the unit-depth ball of radius 4 gives L0, score 0. It provides a lower enclosure only. The upper bound uses the analytic argument and the separate rational verification, with no universal Lean claim.

## Reproduction

Use Python 3 from this directory. The two local checks use only the standard library. Run the third command with the distributed checker in its original task directory structure, replacing the relative checker path as appropriate.

```sh
python3 -I -B verify.py
python3 -I -B independent.py
python3 -I -B path/to/tests/check.py submission
```

See [verified.txt](verified.txt), [independent.txt](independent.txt) and [check_output.txt](check_output.txt). Execution times may vary. [SHA256SUMS](SHA256SUMS) records the file hashes. The selected technical history in [trace.jsonl](trace.jsonl) contains exploratory notes and outputs, with UTC file modification times. It is incomplete. Earlier sketches are superseded by the proof and private information is excluded.

## Sources

[Read and Schulz, (2.1)](https://arxiv.org/html/2609.10478v2) · [Laptev and Weidl, Theorems 2.1 and 2.2](https://arxiv.org/pdf/math-ph/9903007)

Scientific source cutoff 2026-11-26. The earlier Commons title was seen for administrative comparison. No post-cutoff scientific input, author code, record data or existing answer files were used in the proof.
