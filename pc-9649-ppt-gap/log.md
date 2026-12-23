# PC-9649 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T13:34:05Z · target. Test reversibility as subexponential slack of trace duality on a many-copy state. Compare #4221 and #5372. Avoid double limit pitfalls, in particular a fixed-error yield with no strong converse. Check Lami and Parentin-Ganardi.
- 2026-12-23T13:38:39Z · derivation. Smooth kappa times a Gamma-constrained test norm. Scale the test by the trace of the kappa majorant to fuse both optimizations. Parentin–Ganardi S248 with smoothing sqrt(2u) supplies an upper bound on cost, a binary Lami POVM a lower bound on yield. Set u=1/(8n), retain finite overhead, check the other inequality by a repeated block threshold test. Compress both sides with the full permutation commutant.
- 2026-12-23T13:43:46Z · proof. First proof. J=8d suffices because n*4u=1/2. Include topology and full invariant algebra. Check transpose index and finite slack separately.
- 2026-12-23T13:44:25Z · diagnostics. Compared histogram sums and transposes, checked a negative sector missed by restriction to symmetric vectors, Bell optimal points, binomial flag tails and a strict-loss example.
- 2026-12-23T13:45:13Z · diagnostics. Separate and combined SDPs compared on four single-copy inputs. CVXPY with CLARABEL, diagnostic only. A finite objective below 1 is not a reversibility verdict.
- 2026-12-23T13:48:33Z · extension. Is there a spectral decision rule? First idea: put the spectrum of an irreversible state into classical versus pure flags. Smaller direct pair: Wang–Duan rank-two qutrit state against a flagged product/Bell mixture. Both local matrices are diag(1/2,1/4,1/4). Recycle the reversible factor by fixed batches to separate k+1 gaps on one isospectral family.
- 2026-12-23T13:48:48Z · refinement. Wang and Duan Propositions 2 and 3 give exact rates. Avoid catalytic recycling entirely by using typical flag sectors. Direct sum the support majorants across the typical flags for formation. For yield condition on one accepted typical flag. This should give the entire finite ladder of exact gaps.
- 2026-12-23T13:49:17Z · proof. Added the qutrit pair and the direct-sum joint converse. The inverse sign in the two PSD products is required. Typical sectors only, with operator norm a maximum.
- 2026-12-23T13:49:38Z · diagnostics. Integer matrix comparison of the two rank-two states and both marginal matrices. Checked the two majorization identities and exact quadratic-field factors of the transposed test.
- 2026-12-23T13:51:25Z · review. Checked normalization, finite corrections, quantifiers, NPT pair and direct sum sectors. The finite test bounds loss from above only.
- 2026-12-23T13:52:09Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, PPT irreversibility, single-block estimates, PPT cost, isospectral states and identical marginals. Specific-family bounds and zero-error variants are distinguished from the present claim. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Check smoothing direction, the complementary norm, entire-block error, sectors outside symmetric vectors and the typical-flag converse. In particular the finite objective can be below one even with zero asymptotic loss.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The finite checks cover matrix orbits, partial transpose, the antisymmetric-sector control, Bell and flagged examples, and the exact two-qutrit comparison. Numerical optimization was diagnostic only.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Pairing uses timestamps. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators are records of discovery, not additional references. The files contain intermediate stages, not a complete export. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
