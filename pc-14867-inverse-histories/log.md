# PC-14867 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T12:30:42Z · specification. Read PC-14867 and issue 2985. Target synthesis, not validation of preselected PVMs. Extract the finest common classical labels from replicas, then test their coherent prefixes. Require nontrivial dynamics recovered with a state-dependent prediction error and permit multiple descriptions. See the linked problem for the full specification.
- 2026-12-23T12:32:05Z · derivation. Riedel already extracts a finest simultaneous decomposition for suitable partitions. With at least three fixed independent copies and an unread remainder, solve A_i psi=A_j psi together with adjoints on marginal supports. A third site lets either factor move past the other. The algebra supplies terminal atoms. A partition into words gives unique child vectors by summing terminal atoms THEN propagating backwards. A local PVM implements a candidate iff the child supports for different alternatives are orthogonal across all parents. Impose locality, scale, drift and prediction conditions in the same inverse problem. For noisy copies avoid exact nullspaces: bound the high singular tail of mismatch and relate prefix errors to terminal errors by random signs on full sets of words.
- 2026-12-23T12:35:55Z · derivation. Counterexample search. Two logical qubits initially |++>, middle propagator CNOT in the X basis of the first qubit, controlled on minus and flipping the second computational basis. It fixes the coherent sum over first labels but splits every child between both second labels. Undo it before copying both Z bits into three fragments. Every one-time marginal passes. The full prefix test sees the wrong local support. Quantitative extension: for decoder vectors c_p=R_{desc(p)} psi, norm of the stacked errors at any one depth is at most 2 delta by independent signs. Thus the least spectral residual of an unknown intensive operator on the backpropagated children is at most h+4 delta for norm and centers bounded by one. Use this as a necessary inverse screen, then enforce actual projectors and a fitted law in a joint finite constraint system.
- 2026-12-23T12:35:55Z · derivation. For a continuous-time test use two spin blocks polarized along (y,0,x) and (-x,0,y) and a uniform y-field. The commuting empirical Z coordinates follow a planar rotation in mean. Orthogonal copied environmental bits resolve four initial directions. At integer quarter turns a threshold grid gives an exponentially small tail in each product component. A telescoping estimate over projections and the conserved sum of squares control all event subsets at fixed horizon. Also test an exact autonomous two-block permutation and a competing perfectly decoherent phase basis with no local record.
- 2026-12-23T12:37:14Z · proof. Established the inverse prefix iff on allowed supports, the noisy unknown-axis screen and finite projection of joint design, reader and predictive constraints. Next try incompatible moments, rotated bases and a noisy macroscopic limit.
- 2026-12-23T12:37:55Z · diagnostics. Finite tests for copy dimension, quarter turn, Walsh phases and the two-time trap. First experiment prints K^2 times the one-step tail. The bound needs justification especially at small K, so replace it with a direct norm-loss proof and separately bound coherent unions.
- 2026-12-23T12:38:39Z · diagnostics. Added the projection-loss argument S+||v-vK||^2 <= 2 sqrt(K alpha S), revised bounds at all K, and tested the uniform union budget separately for the large spin limit. The earlier K^2 trial bound is superseded. The algebra and marginal trap were checked by rational arithmetic.
- 2026-12-23T12:41:21Z · review. Added a local binary discrimination obstruction and a sufficient error bound obtained by propagating stacked prefix defects. Direct arithmetic gives leakage 1/2 for the tempting but inadmissible coding. The three-site common-label construction is distinguished from the new temporal synthesis.
- 2026-12-23T12:41:56Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, quasiclassical histories, redundant records, source identifiers and environmental fragments. The direct prior is #2985. Related work on rival families, stationary rays and record loss is discussed separately. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Compare coherent child supports with one-time marginals. Try only two readers, an unrecorded phase basis and approximate spin records. Recover the common law before checking the remaining transitions.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The rational checks cover a four-atom common algebra, recovery of two axes, six later transitions, a decoherent unrecorded family, minimum local leakage 1/2 in the marginal trap and spin tail bounds.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.
