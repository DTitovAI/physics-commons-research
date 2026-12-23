# PC-4280 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T17:10:01Z · target. Turn the covariance discrepancy into one-sided contractions and test a finite damping comparison before allowing infinitely many frequencies.
- 2026-12-23T17:10:36Z · auxiliary. Derive the retarded vacuum contraction realization and a finite frequency test for all omitted thermal poles.
- 2026-12-23T17:11:46Z · insertions. Pass from reduced dynamics to the interacting KMS restriction by external leg contractions and decay on the scalar quotient.
- 2026-12-23T17:12:03Z · scan. Compare the tail cost against the core smallest singular values on a coarse exploratory grid. Include unsuccessful parameter choices.
- 2026-12-23T17:12:30Z · design. Replace the frequency grid by finite matrix inequalities from stable invariant subspaces. Numerical margins are exploratory.
- 2026-12-23T17:13:26Z · integer. Use rounded metrics only as witnesses, checking the strict inequalities by integer fraction-free elimination at g=1, U=4, tan(beta/2)=1/4.
- 2026-12-23T17:14:59Z · diagnostics. Compare all finite Heisenberg columns to a separate Wick derivation, test the pole signs and rational feedback margin.
- 2026-12-23T17:18:46Z · proof. Derivation, scalar quotient, strict feedback test and identification by insertion against normal states.
- 2026-12-23T17:22:32Z · review. Stress tests of the lost scalar, thermal tail and coupled reference. Compare the previously submitted regimes and published methods.
- 2026-12-23T17:23:33Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, interacting impurities, mean-force Gibbs states, return to equilibrium, auxiliary fermions and thermal poles. The same-card result was #3093. The search also returned a bound-state transport result and a distinct screening problem. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Check the Wick signs against the exact four-mode Hamiltonian, retain every bath-only direction, and verify the integer quadratic inequalities. Test whether reduced decay can be upgraded to convergence in the presence of external reservoir fields. The latter step distinguishes the coupled state from an unspecified stationary state.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script constructs rational witnesses and checks both matrix inequalities on all 255 nonscalar core directions by exact integer minors. Finite Hamiltonian columns and thermal kernels have additional floating-point consistency checks. The continuum reduction and identification of the coupled state require mathematical review.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
