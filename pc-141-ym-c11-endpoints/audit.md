# Checks on the lower endpoint

The [proof](proof.md) uses an analytic reduction followed by a finite rational certificate. The following internal checks target the reductions most likely to change the answer. The scripts are not a formal verification of the analytic argument.

## Normalization and short periods

The Wilson exponent per face is $2\operatorname{Re}\operatorname{Tr}V=6x$. The insertion $x$ uses one sixth of the sum of the two conjugate characters. In a spatial slice there are four squares through a link, and six in four dimensions. The cut uses a positive power of a positive transfer, with no parity assumption. The [incidence control](controls.py) enumerates integer periods 3 through 8, all four choices of time axis and all three spatial planes. Translation fixes the base point. Each of the 72 cases has twenty distinct external faces and precisely four faces connecting the two chosen squares. At period two the incidence argument would change.

## Projections, signs and common outputs

The [color calculation](audit.py) checks all 2,738 entries of the small corner Gram matrices, including 338 diagonal terms, by projecting tensors in coordinates. It compares inner products even for nonorthogonal basis vectors in traceless subspaces. The certificate bounds higher input labels by the surplus of the scalar cost. It does not truncate the measure. Entire isotypic components are kept as outputs.

The componentwise inequality in §4 needs an inverse with nonnegative entries before passing to Euclidean norms. The row sums of $B=cI-M_{AA}$ are positive. The matrix to test is obtained by congruence, with $B$ on the left and its transpose on the right of $\Delta_A^{-1}$. Each shared output contributes one outer product with its off-diagonal entries intact. Exact elimination gives positive pivots on all 146 matrices.

To remove the endpoint constraint while preserving $\alpha$ and $\zeta$, set $b_0$ to zero and add its former value divided by four to $w$. For the input with three trivial links followed by $\bar 3$ in the corner types $(3,1,1,\bar3)$ the pivot then lies strictly between $-0.0841$ and $-0.0840$. The [control](controls.py) evaluates this row directly. This is a failure at the selected parameters only.

## Adjacent slice and character tests

The central face contributes the contracted Hessian in §5. The twenty neighbors have combined coefficient 2.025, the temporal connections add 0.455, giving 2.48. Replacing the quadratic probe by $0.17434x$ with the other parameters fixed fails the certificate. The same happens when keeping the quadratic probe and asking for $0.4551$.

With the stated choices a Taylor truncation at 24 fails the bound on total allowed charge. Degrees 28, 32, 36 and 40 pass. Degree 32 yields zero positive charge from the finite part and a tail below $1.21\cdot10^{-10}$, with an allowance of $2\cdot10^{-5}$. All comparisons use rational arithmetic. The printed decimals for the charge and tail are for display.

The numerical improvement concerns the lower endpoint only. The upper bound reported elsewhere is not certified by this package. Independent mathematical review of the transfer, the corner map and the integration-by-parts steps remains appropriate.
