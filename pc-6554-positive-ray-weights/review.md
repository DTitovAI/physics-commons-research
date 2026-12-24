# Comparison, exact example and internal checks

## Scope

[Angeris, Section 3.2, equation (15)](https://arxiv.org/pdf/2208.04411#page=14) discusses selecting finitely many weights for a lower bound. [PC-6554](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6554) asks for an efficient guarantee relative to the all-weight dual on a stated overlapping class. The claim here is the latter. The additional steps are the sign-cone decomposition of dual certificates, a single bordered block per unoriented ray, and strict recovery of positive weights. General full-rank design matrices, exact attainment by positive weights at zero tolerance, and the physical duality gap are outside the theorem.

## An exact comparison

Take $g\ge1$ ports, $m=n=g$, $d=2g$, $A_0=I$, $b=\mathbf1$ and $f(z)=\sum_j z_j^2$. At each port the two matrices are $e_j e_j^T/6$ and $e_j e_j^T/3$. Both have exactly the same range. The nominal field is $\mathbf1$. The physical minimum is $4g/9$ because each port is driven by a coefficient at most $3/2$, attained by setting both controls to one.

For the single uniform weight the matrix constraint at $z=s\mathbf1$ reduces to $(1-s)^2\le(5/18)s^2$. Indeed the residual matrix is $(1-s)^2\mathbf1\mathbf1^T$ and the right-hand matrix is $(5g/18)s^2 I$. The value $s=33/50$ satisfies this test, so weak duality for that constraint gives

$$
 B(\{w_{\rm unif}\})\le1089g/2500 < 4g/9.
$$

With the global weight $(1,2)/(3g)$ repeated at each port and multiplier $\frac{4}{3g}\mathbf1\mathbf1^T$, the Lagrangian becomes

$$
 (2/3)\sum_j z_j^2+\frac4{3g}\left(g-\sum_j z_j\right)^2 .
$$

Its minimum is $4g/9$ at $z=(2/3)\mathbf1$. Thus $B_{\rm all}=4g/9$. This instance admits an exact one-weight certificate. The general bound of $g$ rows for these modules is only an upper bound.

The program separately tests recovery with $g$ global positive weights, one for each axis. For $\epsilon$ in the tested list take $\eta=\epsilon/(4g)$, scale the two active shares $(1/3,2/3)$ by $1-\eta$ and spread $\eta$ over all $2g$ entries. With multiplier $4/3$ on each axis and $c^2=1/(36w_1)+1/(9w_2)$ for the two active coordinates, the actual Lagrangian infimum per port is $\lambda-\lambda^2/[1+\lambda(1-c^2)]$ with $\lambda=4/3$. This evaluates the loss exactly. The universal precision guarantee comes from Section 5 of the proof.

## Cross-check and failure modes

An independent way to see the ray reduction on the *lifted constraints* is to take $X\succeq0$. The all-weight family for this fixed $X$ is equivalent to

$$
 \|X^{1/2}R^Ty\|\le\sum_i |u_i^T y|\sqrt{\operatorname{tr}(H_i X)} .
$$

This follows by Cauchy–Schwarz and an infimum over positive weights, allowing limits when some factors vanish. On each sign cone the right side is linear and the left side subadditive. It suffices to test the rays. This check by itself would leave duality and weight recovery unresolved. Sections 3–5 establish both directly on certificates.

* When the direction is on a wall, columns with $a_i=0$ are inactive on every contributing ray. Their unused mass gives $\sum W_j<1$, in the safe direction of Cauchy–Schwarz.
* An independent check of merging uses $\left(\sum_h \lambda_h\right)^2/(\sum_h t_h)\le\sum_h \lambda_h^2/t_h$ on each active index, omitting zero terms. Inactive charges with zero multiplier can only weaken the bound.
* Filling zeros directly in an equality row may overspend the simplex mass. Strictness in (2) supplies the slack before (3). A weak optimizer without the explicit correction need not give a feasible bound.
* The program tests a nonorthogonal two-output family containing a repeated column line and both diagonals. It checks semidefinite dominance and exact column costs for 360 atoms before merging and recovering positive weights.
* The threshold on the nominal field excludes zero local response. Without it the compactness argument used for bit complexity would require an alternative estimate.

These are internal checks, not independent expert validation.
