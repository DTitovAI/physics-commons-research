# PC-1434 · Technical log

## Scope correction · 2026-12-23T19:43:30Z

**Partial result.** The structural classification is for commuting diagonal projectors on nested or disjoint tree blocks, including transfer from a prescribed input. The comparison uses a common time cap $T=4$, with $2N-1$ channels for a full binary tree. A separate sufficient compression theorem applies at bounded active width, including nonconvex control sets. We do not classify general noncommuting libraries or settle the suggested polynomial dynamical Lie algebra dimension question.

Theorem 1 sums over admissible lists with Kraft weights and takes a limit as $p$ grows to recover the mass at a closed tolerance. Theorem 2 uses continuous small-ball probabilities. The tensor matrices can have side length $N^{2p}$ for states and up to $N^{2Np}$ for gates. Neither test supplies a general structural property of targets and Hamiltonians that resolves the question. Theorems 3 and 4 classify only the tree model. Theorem 5 gives a sufficient regime under simultaneous width and resource bounds.

The original technical records below and the archived traces document the earlier development. The revised issue, README, proof and review supersede any broader characterization there. The original code and output are unchanged. A local rerun reproduced the stored output byte for byte.

## Work record in UTC, started 23 December 2026

- 2026-12-23T12:56:25Z · specification. PC-1434 and issue 3011 distinguish a structural criterion from an exponential finite-record test. Consider small-ball probabilities under a one-pulse ensemble and cut invariants for nested diagonal controls. Require identical capped reachability in comparisons. Bulk catalogue and prior submission texts omitted. See the public links.
- 2026-12-23T12:59:34Z · derivation. A determinant of a binomial polynomial acting on the squared gate error detects a single bad eigenvector. Apply it to tensor moments of the continuous single-pulse distribution. Separately, a tree library gives a necessary and sufficient cut criterion under the same capped reachability. Edge-disjoint paths can witness pure-state obstructions as well as gate obstructions.
- 2026-12-23T13:01:44Z · derivation. With simultaneous sparse addressing all tree differences fit in one duration-four pulse after principal-angle reduction. Singleton projectors give the same full real torus under a constant time cap. A discounted one-step resolvent removes the description budget from the operator test. Use a discrete weight for exact boundaries and continuous uniform pulses with a spectral filter for robust precision.
- 2026-12-23T13:04:12Z · derivation. Averaged single-pulse tensor powers act by Volterra convolution in remaining time. The closed filter has a one-sided cutoff. For continuous controls the duration cube is shrunk before thickening, including points that exhaust the cap.
- 2026-12-23T13:05:39Z · proof. Derived the exact tree comparison, including the arbitrary-input and fixed-input variants. A common factor pi/4 permits exact dyadic reduction modulo two, whereas arbitrary wraparound by 2 pi could spoil the naive finite-code assertion.
- 2026-12-23T13:05:39Z · diagnostics. Compared minimum tree changes with direct sign products on all masks through eight leaves. Tested both orderings through 256 leaves, endpoint overlap, a two-pulse resolvent, a bad eigenvector and dyadic phase wraparound.
- 2026-12-23T13:07:42Z · review. Separated count of nonzero coefficients from time intervals and compared #3011. Added a compression proof using actual pulse labels at bounded active width. Checked moment order for gate and transfer, one-sided time and tolerance boundaries, global phases and prior scope.
- 2026-12-23T13:08:10Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, open-loop control, control Hamiltonian, pulse description, easy objective and the Jacobs paper identifier. Issue 3011 gives the earlier results for this objective. Nearby feedback and control questions have different targets. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Check a saturated time cap, errors in a single direction, free common phases, and constant-duration synthesis with many named channels. Test whether sampling can avoid using an inadmissible time average.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Direct checks cover all sign masks through eight leaves, directed widths through 256 leaves, a finite resolvent, a bad eigenvalue and dyadic phase compression.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
