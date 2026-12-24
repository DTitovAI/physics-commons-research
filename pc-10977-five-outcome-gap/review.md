# Internal review of PC-10977

## Requirement check

| Requirement | Construction and check |
|---|---|
| One explicit finite POVM | Set $k=18$ in (8). The moment rule is finite and rational. It gives five effects on an 18-dimensional complex space. |
| Hierarchy at level equal to dimension | Use $k=d=18$ with the same input in every position. Visibility one fixes each noisy marginal to the input itself. |
| Positivity of every lifted block | $W^*W=p^k W$ has exactly the weight in (8), and $W$ has degree at most $12k$. Strict positivity of the base moment matrix covers all complex linear combinations required. |
| Full swap constraints | For a simple tensor, tracing out the first factor after the swap gives $\operatorname{Tr}_1[V(A\otimes B)]=AB$. The reverse ordering also vanishes for distinct labels. This works before applying the functional, including the residual outcome. |
| Strictly smaller true visibility | Projective mixtures obey (5) under (4), whereas (8) satisfies (4) and violates (5). Compactness gives strict inequality at the optimum. |

## Objections checked

* **Could high ranks invalidate the obstruction?** A common subspace follows from equality of the expected ranks in each of three inequalities. The separator holds vector by vector on that entire subspace, including dimension zero. Summing over a basis handles higher ranks. No hidden rank-one assumption is needed.
* **Are complex coordinates or zeros a loophole?** The two equations imply $|df|^2=|df||ae|=|ad||ef|=|abcd|$ without division. The sign test bounds a real part by an absolute value. The code also tests a Gaussian integer grid.
* **Does reusing ambient dimensions preserve polynomiality?** The central projection uses a second denominator. Its pullback to $R(v^\perp)$ follows from $(RCv)^*Ru=v^*u$. Normalization by $c_0$ makes the new factor's constant term one. The code clears rational coefficients and verifies all 25 ordered product identities coefficient by coefficient using base 32 for the three exponents. No exponent exceeds 24.
* **Does reweighting destroy the negative value?** The maximum total degree added by $s^{2k-1}h^{2k}$ is $24k-6$. Multiplication by the quartic stays within $24k$. For the correction estimate, $B\ge 2^{14}$ and $864<2^{10}$ suffice since $D=12k$. The two Schur complements for the low blocks after subtracting $I/8$ are $7/8-12/(18-1/8)>0$ and $7/8-(5/4)^2/(2-1/8)>0$.
* **Does the witness contradict asymptotic convergence?** The input depends on the level. No fixed-input separation as the level tends to infinity follows.

## Scope and earlier submission

Theorem 2 of [#2894](https://github.com/OpenRSI-Foundation/physics-commons/issues/2894) already disproves the universal equality under PC-9503. This submission supplies a smaller construction and includes a rational prescription. The result pertains to the specified hierarchy. No minimal size, practical floating-point separation, or improvement of the earlier general semidefinite representation obstruction is claimed. The optional positive-definite version follows by openness and does not provide a numerical noise margin.

All checks here are internal. The code avoids instantiating vectors in dimension $18^{18}$ or listing $5^{18}$ blocks. The all-level argument and the sign of the full functional follow from the mathematical proof.

## Negative controls

At $\epsilon=1$, the vector $(1,0,0,1,1,1)$ satisfies only the second relation in (1) and gives $-2$ in (2). The vector $(0,0,0,1,0,1)$ satisfies only the first and gives $-3$. Thus the proof cannot silently drop either overlap. Omitting $h$ from $p$ would leave the central projection denominator uncancelled in the construction as written.
