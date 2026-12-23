# PC-90065 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T14:40:14Z · target. Superseded endpoint attempt before discovery of the match to 1080. Determine the sharp memory coefficient for the finite-state positive linear system. Test necessity by deleting an invisible part of a tilted excursion, while coupling the same terminal response and accounting for every earlier withdrawal.
- 2026-12-23T14:41:17Z · derivation. Superseded endpoint attempt before discovery of the match to 1080. Derived the cut and splice converse. The preceding composition is allowed to depend on the whole past. Test hidden withdrawals using the last crossing of one half.
- 2026-12-23T14:42:13Z · derivation. Superseded endpoint attempt before discovery of the match to 1080. Record normalization, fractional moment tail, and finite-horizon reduction. The old term and the large integrated forward flux must stay outside the kappa moment.
- 2026-12-23T14:42:57Z · proof. Superseded endpoint attempt before discovery of the match to 1080. Necessity. A saturated sequence must have an early seed. Compare the terminal rate event under two tilted path lengths by strict transition positivity. Bound actual withdrawals through intermediate-time inverse likelihoods and a last-crossing argument. Superseded manuscript or review omitted. Priority for the threshold belongs to 1080.
- 2026-12-23T14:43:18Z · proof. Superseded endpoint attempt before discovery of the match to 1080. Boundary coefficient attained by a terminal test with L^(2/3) slack. Constant positive rates of different powers also give a positive gain for every memory length. Superseded manuscript or review omitted. Priority for the threshold belongs to 1080.
- 2026-12-23T14:43:53Z · diagnostics. Superseded endpoint attempt before discovery of the match to 1080. A single choice of moment increment was tested numerically near extreme roots. The small-root comparison failed. Check the strict sign by rational determinants with decreasing increments.
- 2026-12-23T14:44:02Z · diagnostics. Superseded endpoint attempt before discovery of the match to 1080. Exact comparison via positive definiteness. The first moment step fails for kappa=1/100, but three halvings suffice. Checked five roots, three window fractions and twenty semigroup comparisons.
- 2026-12-23T14:44:21Z · review. Superseded endpoint attempt before discovery of the match to 1080. Checked random-index conditioning, early withdrawals, terminal law, exactly critical length and arbitrary jump-time rules. The three halvings in the diagnostic note are one per tested window at the smallest root. Superseded manuscript or review omitted. Priority for the threshold belongs to 1080.
- 2026-12-23T14:55:50Z · target. Catalogue lists the same endpoint and converse in issue 1080. Do not submit that result again. Test a distinct intermediate-window formula using a tail ratio.
- 2026-12-23T14:57:15Z · derivation. For the half-root class the height cancels from the erasure condition. Investigate exact sufficiency and necessity against suffix costs.
- 2026-12-23T14:58:25Z · derivation. Use the worst ordered drop to rule out two-stage withdrawals. Last entrance crossing separates costly fresh input from amplification of old mass.
- 2026-12-23T14:58:52Z · derivation. The converse variational expression is attained using two consecutive exponential tilts. A short-window interval at every root uses the deterministic drop bound.
- 2026-12-23T15:00:33Z · proof. Replacement manuscript. Scope restricted to the gain curve and plateau. Contributing bands and observed suffix drop estimates.
- 2026-12-23T15:01:31Z · proof. Last threshold crossing, one-unit bridge, ordered loss inequality, matching constructions for both statements.
- 2026-12-23T15:02:04Z · diagnostics. 264 rational margin tests and 302 comparisons of the spectral maximum against a grid. The internal coefficient 20/11 gives exponent exactly 8/11.
- 2026-12-23T15:03:30Z · review. Checked overshoots, deterministic shift, uniform drop and shifted charge comparison, boundary coefficients and the limitations of the saved prior text.
- 2026-12-23T15:04:59Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, environmental memory, phenotype switching, composition feedback and growth in a Markov environment. The live number search did not recover 1080. The catalogue lookup did. The locally saved issue text matches the listed result. Its manuscript could not be retrieved. The earlier diagnostic about the small root required a single halving per window, three in total. It concerns the superseded threshold argument only. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

The transferred flux could vanish even when the terminal rate is large. Equation (16) uses the actual charges and bounds the loss from two successive withdrawals. Section 2.2 handles overshoots at the entrance level.

Final reproduction in this folder used Python 3.9.6, standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks 264 rational margin combinations, two exact spectral examples and 302 comparisons of the variational envelope with a direct grid.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators are records of discovery, not additional references. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
