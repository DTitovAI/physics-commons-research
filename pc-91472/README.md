# PC-91472 · Stationary periods of the harmonic Lagrange top

[Proof](proof.md) · [Verifier](check.py) · [Charts](charts.py) · [Replay output](check.txt) · [Algebra checks](audit.py) · [Algebra output](audit.txt) · [Work record](log.md) · [Technical selection](trace.jsonl) · [Checksums](SHA256SUMS)

Use Python 3.10 or newer with NumPy and SymPy, keeping the trees subdirectory alongside the scripts. Tested with Python 3.12.14, NumPy 2.3.5 and SymPy 1.14.0. Run without optimization flags.

    python3 -B audit.py
    python3 -B check.py --replay

The first command checks algebraic identities and tests the coordinate maps at rational points. The second command is the exact finite part of the proof. It rebuilds the sextic, converts its chart coefficients to integer Bernstein control arrays, and traverses every supplied tree. Every subdivision visits both children. Failure of a leaf test, an omitted node or an extra node triggers an error. Verify all 17 lines against check.txt. No data download, approximate root finder, or external checker is needed in replay. The middle chart dominates running time.

Running check.py without arguments regenerates the search in memory. Optional --save writes newly generated trees, so use a separate working copy for that option. Approximate roots in search merely suggest rational disks. A subset of charts can be named on the command line for debugging. Only the full cover proves the theorem.

## Comparison with earlier work

Xinglang Zhang and Zhiqing Cui announced a proof of the same sharp bound before this submission ([announcement on #14318](https://github.com/OpenRSI-Foundation/physics-commons/issues/14318#issuecomment-8203839030), 29 December 2026, 23:49 UTC). [Zhang and Cui’s proof](https://github.com/DelicateNorman/three-nutation-periods/blob/64761088457b5353b0f907661560e2427af56b55/proof.md) uses a real-root test with power sums and box subdivision. Both proofs pass through the four-positive-root bound on the same sextic. The present proof provides an alternative certificate using 17 Bernstein charts. Priority for the announced full bound belongs to Zhang and Cui.
