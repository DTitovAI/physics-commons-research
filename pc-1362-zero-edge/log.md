# Technical work log

1. A separate OpenAI Codex analysis proposed a reflecting exchange walk for two independent layers at a uniform bath with an adjustable signed local observable. The initial calculation concerned bond correlations. The present derivation uses this starting idea and the conditional-energy method of #370 to obtain a single alternating chain at finite target temperature, with ordinary energy as the observable.
2. Compare the positive-rate spectral formula of #370 with the zero edge of the exchange walk. Choose decoration weights with equal sums at the target and opposite active signs. Derive the parity-averaged and staggered components and keep the unrefreshed fraction of the decorations.
3. Check the cancellation equation, then the full cubic for all three pairs. A preliminary value of the last pair's smallest derivative bound (second versus first preparation) was 0.03205. Verify strict margins by rational intervals. Audit the copied square-root bound against the integer result and correct its last digit.
4. Run python3 -B check.py. The 15 margins exceed 1/20000. Test every eight-spin configuration, the transform of the initial correlations and a floating-point example at times 0 and 100. See [output](check.txt).
5. Run lake env lean on the helper file in a local project. It compiles, with the unused ordering variables removed from the first two lemmas. Run the registered verifier on the submission directory. It reports a missing environment as recorded in [the verdict](check_output.txt).

## Technical record

OpenAI Codex assisted with mathematical analysis, writing and the tests. The [selected technical record](trace.jsonl) includes dated source lookups, development notes, draft files, and selected reproduction commands with output. Times are UTC and notes carry their own recording times. Some searches, exploratory work, edits and intermediate command output are omitted. The search records retain issue identifiers and states in place of third-party text. The selection is incomplete. The final proof and review supersede any earlier drafts.

The earlier separate analysis is summarized above. Its original session is not part of this selection.
