# Technical record · PC-91245

All dates below are 2026-12-28 UTC. See [the recorded technical events](trace.jsonl) for timestamps and snapshots.

- 16:18–16:26. Compared the card with Zhang and Cui's [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11141) and [pinned proof](https://github.com/DelicateNorman/diurnal-recoil-storage/blob/981bb0f1ec736ebefa5330f14639913a45cd490c/proof.md). Their calculation treats the central band. A uniform comparison must vanish with the first-mode loss. Derived a disk constraint from partial fractions of the inverse admittance.
- 17:33–17:36. A direct bound on two separate temperature profiles loses precision near zero loss. Scaled their difference and evaluated a contrast trial at the true reference. Retaining the mean alongside the Schur complement reduced the error. Tested the difficult corner at several grid sizes. The final 400-box calculation gave a smallest lower numerator of 176580150121 in units of $10^{-12}$.
- 17:43–17:47. For the low-storage side, used a separate time-reflection argument. The derivative energy bound gives a positive minimum at high loss. Four explicit night chords give a lower bound for the comparison temperature. Wrote the residual proof and verified the harmonic tail is included.
- 17:47–17:48. Ran the separate direct evolution checks. The last high-loss store did not reach the periodicity tolerance within 100 periods. Raised the cap to 600 with the tolerance unchanged. The comparison passed, as did the repeated certificate. The commands and outputs are in [README](README.md) and [check_output.txt](check_output.txt).

## Internal review

Checked the imaginary-part sign using the convention of the statement, the empty-store equality, the two zero faces of the parameter rectangle, and the distinction between the true scalar reference and its polynomial trial. At high storage the trial polynomials only propose integer data. Every nonlinear coefficient is recomputed without circular convolution. The high-loss proof uses odd test functions, where the zero eigenvalue of the real admittance is absent. An attempted extension to all losses fails because the derivative bound degenerates at small A and the secant estimate at high storage has insufficient slack at small B. No universal verdict is claimed.
