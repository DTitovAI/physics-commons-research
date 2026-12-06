# Why the two fixed local terms cannot simply be combined

Write $A$ for the first 20-spin term with its triplet subtraction and incidence penalty both removed, and $B$ for the second term with its triplet subtraction removed and no local attenuation applied yet. Both sum to the physical $K$ at $(0.63,0.09)$ under the averaging convention in the [main proof](README.md). On the same support put $A_r=\mathcal P^F_r(A)$ and $B_r=\mathcal P^F_r(B)$ using the same projector on the six marked dimers.

**For every $57/100\le r\le 1$ and every real $t$, the local matrix $t A_r+(1-t)B_r$ has a negative direction.** The case $r=1$ tests the original undamped local terms. This obstruction includes extrapolation outside the convex interval.

The [two integer vectors](common.json.gz) are in the same sector, passive mask 2 and positive spin-flip parity, of dimension 4719. Use the unnormalized basis from the positive tests. On each vector the quadratic forms of $A_r,B_r$ have the shape $(a+rb)/q,(c+rd)/q$ with $q=102400000000$. The [exact values](limit.json) come from sparse integer products before any division. On the first vector both $c+rd$ and $(a-c)+r(b-d)$ are strictly negative at $r=57/100$ and at $r=1$. On the second vector $c+rd$ is strictly negative at both endpoints and $(a-c)+r(b-d)$ is strictly positive at both. All four signs extend across the interval by linearity. Use the first vector if $t\ge0$ and the second if $t<0$.

[Verification](limit.py) rebuilds the rational matrices independently of the guide eigenvalues. The optional vector proposal step used minimum eigenvectors at $r=2/3$ for $t=0,-1$ rounded after scaling by 100000. The exact tests use the archived vectors.

A negative expectation of one local term does not give a state of negative total energy. A different redistribution of interactions, a larger support or a different proof can evade this two-dimensional test. The interval between $1/2$ and $57/100$ is also left undecided by these tests.
