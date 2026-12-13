# Work log · PC-1656 · 13 December 2026 UTC

1. Compared the public problem with the identity viscosity case, commuting case, the entropy condition and work on stability matrices. Looked for previous work on variation growth, including scalar discrete dispersion. Read the current catalogue and queried GitHub for PC-1656 in titles, bodies and comments, across both issue states. No indexed issue was returned in this query. That does not certify novelty.
2. Chose characteristic diffusion with a vanishing first diagonal entry and nonzero skew coupling. Transformed back to obtain a symmetric positive physical matrix. Computed the two roots and identified two different frequency widths. Proved the lower estimate on a filtered band, retaining both endpoints of one fixed physical jump.
3. Checked the small frequency error by a dyadic argument. Added the block criterion to handle isolated finite frequency contacts. Tested stability of the lower bound under a genuinely varying scalar multiplying the diffusion.
4. Used inverse mass coordinates to put nonlinear transport and state-dependent viscosity on the same two waves. Corrected a preliminary square-root exponent in the damping crossover. The bound for the oscillation parameter is the square of the norm scale. The corrected peak norm has exponent 1/4, with exact cutoff algebra in the Lean file.
5. In the first Fourier experiment the difference of two primitives approached its asymptotic slope too slowly for a tight finite-grid check. Separated the evolved primitive and the translated inviscid term. The script retains the error column, tests the triangle bound and checks the slopes only on the evolved band terms. The comparison is diagnostic. The physical error proof uses an upper estimate on the lower-order translation term.
6. The default basic real-number module was unavailable in the local Mathlib build. Switched to the installed analysis module. Both the final local Lean run and Python replay succeeded. The separately registered target has no submitted solution in these files.

7. Evaluated the unfiltered two-edge pulse in the physical components on a periodic box, including an extra grid refinement. Its TV increases and its error decreases at every sampled viscosity reduction. Finite-grid, finite-range slopes still differ from asymptotic exponents.

8. Cross-checked the newly displayed open part in PC-1656 against AIM Problem 359. Recorded the distinction between semidefinite entropy dissipation and uniform coercivity. The negative result addresses the former. The two-field positive-margin block addresses a special case of the latter.

The technical selection is in time order, with relevant public-source queries, calculations, draft edits and checks. Intermediate statements can be superseded by later edits. Searches are discovery records and the source comparison is in the README. The selection records the mathematical files and checks, not a complete session export.

