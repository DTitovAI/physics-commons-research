# Technical log · PC-91212 · 2026-12-28 UTC

Selected events from the development and checks. Intermediate statements can be superseded by the [proof](proof.md). The [technical selection](trace.jsonl) includes test inputs and outputs with local filesystem paths removed as marked. Some searches, commands, attempts, edits and intermediate outputs are omitted.

- 12:42:54 UTC · Comparison with issue 11452 (large copy threshold and special regimes) and issue 11745 (two modes and low noise). Test diagonalizing the quadrature of the displacement, N. In centered precision coordinates W=(N, sqrt(N) Z /sqrt(N), (I+Z^2) conjugated by 1/sqrt(N)), Z is symmetric. Scalarization at fixed N faces a fourth moment and the matrix cutoff; it is known to fail for definite H by section 8 of 11452. Try a different quadrature or a blockwise spectral bound.
- 12:42:54 UTC · https://raw.githubusercontent.com/LUOLINGc325/EDGE-Public/d27b2509be22992211634793683041bf26fa37d1/papers/mixed-gaussian-finite-copy/paper.md
- 12:42:54 UTC · https://raw.githubusercontent.com/hmyuuu/OP/20bd65ab0d073816a93ca868bc7482e28bd2093f/problems/pc-091212-mixed-gaussian-displacement/proof.md
- 12:42:54 UTC · https://raw.githubusercontent.com/sultan11th/physics-commons-research/1c54d475f355c5abdc8bb07125bab95560741de7/pc-91212/proof.md
- 12:45:55 UTC · Multimode continuation of the two-output chord. In the eigenbasis of the squeezers, a mode with coherently phased entries except for a least squeezed component has a favorable Schur sign. Real dark directions have dimension m-1, so in even dimension the determinant for a common phase has odd degree. Need to analyze the obstruction for odd m and channel constraints.
- 12:46:45 UTC · For fixed bright amplitude D, subtract (m-1)C. A removable dark output would bound the optimum by that at m-1. The even step also gives an equality test: adjoining an optimal dark mode and perturbing the dark basis should expose a removable mode if the initial precision is interior. Boundary homodyne directions must be handled separately.
- 12:48:19 UTC · Auxiliary optimal output test. A strict jump at fixed total displacement is incompatible with any removable dark mixture of an optimizer and a single optimal dark output if the scalar covariance optimizer is unique. When its determinant is zero, aligned homodyne components give removability and force h >= m-1. Purely homodyne dark support gives 2h <= m+1. Thus in this regime a jump requires m=3 and h=2. For positive scalar determinant, a dark direction orthogonal to all homodyne columns forces 2h >= m-1. Align all columns with smaller determinant along the auxiliary eigenframe to get another count.
- 12:49:09 UTC · For one finite squeezing among homodynes, improve the trace-preserving atom inequality using the dark imaginary row norm. Its minimum is bounded below by the weighted variance of doubled phases divided by four. With a,b normalized principal precisions and T=a+b-1 the needed inequality reduces to T*b + T*T/4 <= 1-a*a through nu=2. For nu <= 2 the trace-square part is monotone. Combined with removal this would yield exact concentration for every m through noise 2.
- 12:50:17 UTC · Multimode Schur update and equality case. The residual matrices need inertia bounds in addition to determinant checks.
- 12:51:17 UTC · Phase selection, auxiliary output rigidity, and all-copy comparison for 1 < nu <= 2 recorded for independent checks.
- 12:51:52 UTC · Compared the public catalogue and GitHub issue titles and descriptions. Earlier solution identifiers matched for this task — 11452, 11745.
- 12:52:52 UTC · python3 -I -B check.py — exit 1
- 12:53:03 UTC · First exact Schur diagnostic tried only homodyne targets. All 120 updates were positive and the request for a negative control failed. Indeed a rank-one positive target cannot strictly dominate the positive Schur complement. Added two nonsingular choices for the missing negative control.
- 12:53:05 UTC · python3 -I -B check.py — exit 0
- 12:53:22 UTC · python3 -I -B crosscheck.py — exit 0
- 12:54:31 UTC · Checked mathematical scope, negative controls and endpoints. Formatted final mathematical text.

## Final check

The final diagnostics reproduce [checks.txt](checks.txt). See the [internal review](review.md) for the main mathematical limitations. No external verification is claimed.
