# Technical development log

1. A separate AI-assisted technical investigation suggested grouping nearby positive edges in a diagonal interaction, a finite cutoff and the test interaction with diagonal entries $0,1,1,1/3$. That input is summarized here. Its original exploratory session is outside the attached selection.
2. Check the operator inequality in the public problem against the published results in issues 2283 and 2499. Compare with the bond-sector decomposition for commuting chains. Reconstruct the window constraints with the original normalization. Test the diagonal proposal by direct difference constraints.
3. Extend to all commuting nearest-neighbor bonds. The key point is to test necessity on actual large rings and construct a sufficient common potential separately. Keep the two boundary half-sites free in each window.
4. Test what fails without uniqueness. Split at recurrent zero vertices and optimize a ratio of excursion sums over cycles. Use direct single-edge returns to bound the oscillation of a vertex potential. Truncate excursion costs above three and verify that the finite-radius row sum covers this difference.
5. Use a cheap cycle through transient sectors for the lower obstruction on the cutoff. Check the first exact binary radius, nonunique examples and a commuting interaction on entangled half-sites. See the review for details.

OpenAI Codex assisted this investigation and the earlier diagonal analysis. The [selected UTC record](trace.jsonl) gives source identifiers, notes, technical files and finite checks. Times of notes refer to their creation. The record omits some searches, edits, outputs, exploratory work and the earlier standalone investigation. Third-party texts from the submission lookup are excluded. This is a partial record.
