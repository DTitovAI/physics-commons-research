# PC-90644 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T07:05:39Z · specification. Tensor powers of pure loss, 1<p<q finite, no Gaussian or product restriction on inputs. Seek transfer from a sharp one-mode estimate, paying attention to arbitrary inter-mode correlations. Catalogue text omitted. See the linked problem.
- 2026-12-23T07:07:56Z · comparison. Yu v7 doi:10.5281/zenodo.25163864, v2 .25165555 and v4 .25165560 claim the norm formula. The first asks for rigidity without regularization. Also checked Li 2612.28990, Theorems 1 and 3. Look for a new rigidity or stability result.
- 2026-12-23T07:12:46Z · tails. Kraus splitting and spectral moment argument for the regularity of every candidate extremizer. Need to check constants, all real powers and centering.
- 2026-12-23T07:14:11Z · compactness. Approximate the vacuum environment by signed thermal combinations to detect concentration. Test two-sided pinching, off-diagonal suppression and phase equality separately.
- 2026-12-23T07:15:02Z · concentration. Proved nonvanishing by thermal-environment approximation and compactness of maximizing sequences modulo displacements using fixed Fock corners. Includes nonpositive inputs.
- 2026-12-23T07:16:02Z · derivation. Derived the tail bootstrap, faithfulness, polar equality and the transfer to physical equality cases. Explicitly separated the use of Yu's strict comparisons and the certificate-dependent range.
- 2026-12-23T07:17:54Z · diagnostics. Ran python3 -I -B pc-90644/check.py. Checked loss, adjoint, label laws, strictness in small examples and the undamped unit-transmission control. No interval-certificate replay.
- 2026-12-23T07:22:10Z · proof. Distinguished the sharp constants from rigidity and checked additional overlap with Yu, Theorem B on the integer grid. Specified the comparisons imported from Yu and the different compactness setting in Li.
- 2026-12-23T07:22:53Z · review. Reviewed weakly escaping coherences, moment estimates for fractional powers, strict legs and duality. Separated the preprint-dependent classification from intrinsic compactness.
- 2026-12-23T07:23:44Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, the proposal number, the cited sharp-norm work, Schatten, thermal optimizers and pure loss. A result on fixed input entropy and several unrelated problems were distinguished from this claim. The external comparisons include existing equality results at discrete exponents. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Tested weakly escaping coherences, the unit-transmission boundary, the sign of the strict comparison, noncommuting powers and the passage from regularized estimates to physical equality. The main proof works on the actual optimizer directly.

Final reproduction in this folder used Python 3.9.6 with the standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Rational checks cover 432 pairs of ladder identities, four trace dualities, 2,744 two-mode label pairs, thermal matching, coherences and a unit-transmission negative control.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
