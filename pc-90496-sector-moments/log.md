# Development of the sector argument

The [selected technical entries](trace.jsonl) give UTC recording times, source identifiers, intermediate formulas, file revisions and local test output. Some exploratory searches, paths not pursued, intermediate edits and terminal output are absent. Notes describe mathematical steps at the time of recording. Unrelated retrievals identified in the record played no role. The current [proof](proof.md) supersedes all drafts.

1. The local target suggested integrating a regularized determinant over scales, with rays around eigenvalues rather than one norm estimate per annulus. The harmonic wedge opens by $\pi/\gamma$, giving the threshold immediately.
2. Working directly on the infinite-dimensional determinant risks an uncontrolled negative logarithm at zero. Compressing away from zero in Fourier space first makes both circular terms accessible. For the ray estimate the split at the distance to the slit gives matching powers on both sides.
3. Instead of integrating over translated wedges, one wedge and its reflection give a cone tail by taking the smaller endpoint value of a sine. A dyadic sum then handles general integrable monotone weights.
4. For multiplicities, a finite Schur complement and a resolvent residue give a second check on the analytic reduction. The source comparison was expanded after inspecting both the earlier positive statement and the later abstract counterexamples.
5. The tests include the power checks, angular endpoints, and a regularized determinant with a repeated eigenvalue. See the [internal review](review.md).
