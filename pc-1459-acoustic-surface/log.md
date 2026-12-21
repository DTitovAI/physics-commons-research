# Development of the surface estimate

1. Compare the card against #3969 and its pinned proof. The desired infrared example fails the bounded-symbol assumption already at positive temperature. A volume perturbation estimate would grow too quickly after division by area.
2. Test a precision resolvent estimate at positive temperature. Extending it directly to zero temperature runs into singularities on both sides. Instead clip first the symbol and then the inverse. The Schur crossing trace pays for both errors by sums over boundary pairs.
3. Estimate the endpoint separately. A first low-rank trial based on a bounded whitening norm failed for cold momenta. Switch to the diagonal of the inverse and sum the entrywise error. Use closure of the walks and a second derivative for the long-walk tail.
4. Run python3 -B check.py. The first version stopped because the interpreter lacked int.bit_count. Replace this operation with a binary parity count. Symplectic and determinant mutual informations agree at 1.363252, 1.252415 and 1.341233 nats in the three finite tests.
5. Extend the estimate to several isolated zeros by demodulation before spatial differences. Test the mixed-order exponents through dimension 37 and rerun the determinant checks. The output is in [check.txt](check.txt).

## Technical record

OpenAI Codex assisted with mathematical analysis, writing and the tests. The [selected technical record](trace.jsonl) includes dated source lookups, development notes, draft files, and selected reproduction commands with output. Times are UTC and notes carry their own recording times. Some searches, exploratory work, edits and intermediate command output are omitted. The search records retain issue identifiers and states in place of third-party text. The selection is incomplete. The final proof and review supersede any earlier drafts.
