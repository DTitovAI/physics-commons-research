# Revision to issue 4488 · priority and timing complexity

[Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/4488) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/4488#issuecomment-7956136227) · [Revised proof](proof.md) · [Checks](checks.txt)

I have corrected the priority statements and the comparison of the two computational routes. The waiting window, bit length and fixed-graph exponent have antecedents, and applying an existing integer programming bound to (4) improves the dependence on precision compared with subdivision. The direct argument uses the sine recurrence, positive triangular averages and an error budget for extracting a singleton. The timing examples remain numerical and algebraic checks of the construction. They give no evidence for priority or asymptotic runtime.

On 2026-12-22 at 20:03:04 UTC the supplied checks were rerun with assertions enabled. Their output matched the accompanying file. The original materials at commit 453470ad37c51702fdd4e6b84db59047bbff63e7 remain historical. The current proof and scope supersede the earlier statements.

The [selected technical record](trace.jsonl) contains version checks, a retrospective note, file digests, verification code, the replay command and output. It omits private paths and environment identifiers, some lookups, exploratory work, intermediate edits and earlier output. Timestamps on notes are recording times. No independent expert verdict or official automatic check is claimed.
