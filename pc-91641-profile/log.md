# Work log · PC-91641

1. Compared the stated schedule with the one-time result of Shen, Kuang's process extension and the earlier literature on other indices. Retained the single-time frozen coupling from Shen.
2. Considered multiplying the block time fraction by log n. The fixed-fraction tail alone is insufficient for a growing cutoff. Recentered the inverse count by a truncation at the expected count scale and derived a tail estimate up to the moving endpoint.
3. Removed translation by using a continuous logarithm with a sine subtraction. This also handles macroscopic blocks. Taking moduli then recovers the length profile. Restoring the mean uncovered the additional log moment.
4. Used truncation of the observation time to get a dilation inequality, then constructed schedules by allocating time fractions within successive epochs. A vanishing share of long blocks retains a finite translation.
5. Checked the renewal inequalities with exact arithmetic. A first numerical screen with 12000 blocks at each power put the slowest endpoint outside a fixed tolerance. Comparing common exponent endpoints 45 and 180 resolved the finite-range discrepancy. Both attempts are in the technical record. The limits follow from integral comparison.

OpenAI Codex assisted in research, derivation, writing and checks. The [dated record](trace.jsonl) combines selected technical excerpts of the Codex session export with working notes, source references, computations and drafts. This is a redacted selection. Local identifiers and private details were removed. The final files determine the claim.
