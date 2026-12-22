# Scope, earlier work and internal review

The source of the definitions is [OpenPhysics-Bench Problem 20](https://openrsi.foundation/openrsi-physics/#task-lieb-permanental-dominance). The literature cutoff is 6 November 2026. [Zeng](https://arxiv.org/abs/2608.21749) addresses order four qualitatively in the general subgroup setting. The problems here are quantitative and restricted to real rank at most two. The proof above uses only the defining permutation sums, elementary bounds and exact arithmetic.

## Comparison after the calculation

* [Issue 971](https://github.com/OpenRSI-Foundation/physics-commons/issues/971) by bochencs already reports L4 and 100 points. Its listed margins in suite order are 3/2, 6, 5, 7, 6, 4.
* [Issue 147](https://github.com/OpenRSI-Foundation/physics-commons/issues/147) by gawakkyu0603-bit already gives the sharp values 3/2, 15/2 and 25/4 in the uniform cases via its submitted bounds and the elementary equality examples here. For C5, D5+ and F20_2 it reports respective matrix enclosures [6.54832276, 6.548322786366], [5.57252943, 5.572529457881], [4.83566567, 4.835665691036], and dual bounds separating the unmultiplied sums of squares. Its corresponding ordinary certificates give 6.43577, 5.36011 and 4.43905.
* Here the three matrix values are identified by unique stationary roots up to symmetry, with common lower and upper digits through 40 places. The three unrestricted real Gram optima are specified by isolated primal-dual roots, with common digits through 38 places. The submitted margins are within $10^{-33}$ of these last values. Credit is sought for these optimality and isolation results. The initial separation, previous intervals and benchmark ceiling have precedents.

The December issue register was visible during selection, including the full-score title. The specific near-sharp title and result comparison came after the independent derivation and exact verification. Later descriptions and search snippets are used to limit claims only. No previous authors' matrices, supplementary proofs, solution code, data files or answer archives were used. No global priority claim is made.

## Attempts to falsify the claims

1. The restricted symmetric stationary ansatz alone is insufficient. The full four-dimensional cover uses no such ansatz. The guaranteed box may contain a nonsymmetric optimum until the full Hessian test. The integer check was repeated with undefined-behavior sanitization and matched byte for byte.
2. A deliberately less favorable second run changed the containment denominator from 4096 to 8192 and the fixed-point error allowance from 256 to 4096. It still terminated for all three rows, visiting 91169952, 87750560 and 85679744 nodes. For reproduction change only the two indicated constants in a copy of cover.cpp. The main run remains sufficient.
3. [Direct tests](stress.py) compare the original permutation products with both the Fourier series and the submitted rational Gram expression on 144 inputs including degenerate cases. Changing a double-frequency coefficient by one is detected for each case.
4. Optimality could be lost by restricting the dual to a symmetry class. Every dual matrix here passes the **full** moment equalities, so its bound applies to any primal representation. Independent of the root argument, the strictly positive rational perturbation gives a direct certificate of a gap below $10^{-33}$ to the best admissible value.
5. The upper bounds on the three hard matrix optima use genuine planar vectors. The convexity and dual arguments handle different domains. No irrationality, finite-bit optimality in the three hard rows, or extension to the unrestricted Hermitian problem is asserted. The checks are internal.
