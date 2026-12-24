# YM-C4. How large must the mixed-boundary test be?

[Statement and proof map](proof.md) · [What changed since 6601](5-comparison.md) · [Scope and checks](audit.md)

The main result is a necessary scale for one proposed route to weak-coupling plaquette decay. It applies to three-dimensional isotropic SU(2) and SU(3), at fixed lattice spacing. Neither the original block nor the mass-gap problem is claimed solved.

Read [1](1-seam.md), [2](2-rectangles.md) and [3](3-winding.md) in order for the finite theorem. [Part 4](4-periodic.md) gives the periodic-loop extension and a separate conditional comparison with the local observable. Only the SU(2) two-sided comparison uses the prior Gibbs-state loop estimate. Only the additional neutral-ratio implication uses the earlier passage from the three finite tests to infinite free-box limits.

To reproduce the diagnostic output, in this directory run

```text
python3 -I -B lags.py
python3 -I -B paths.py
python3 -I -B seam.py
python3 -I -B shells.py
```

Use Python 3 with assertions enabled. See [expected output](check_output.txt) and [checksums](SHA256SUMS). These tests certify neither the mathematical proof nor expert acceptance.

[Development notes](log.md) · [Selected operations](development.jsonl) · [File digests over time](history.jsonl) · [Diagnostic reruns](trace.jsonl). All timestamps in these records are UTC. The technical extract is partial. It is not a full original session export.
