# Checks on the geometric argument

This is an internal audit of the [proof](proof.md). No independent referee verdict is claimed.

## A second derivation of the graph test

Use the local round target $h_*=r^2\gamma$, $x=\cos\vartheta$, $\phi=x$ and $v=-x$ in (5). Write $q=1-x^2$, $R=1-apx$, $l=a/R+\eta x$, $B_*=1-p^2q/r^2$ and $k=l-a\tau/R$. On the graph let $A_*=r^2/q-p^2$ and $G_*=r^2q$ be the two *ambient angular* coefficients. Their angular derivatives at fixed $t$, evaluated on the graph, are
$$
 (A_*)_x=2plA_*+2r^2x/q^2,\qquad (G_*)_x=2plG_*-2r^2x .
$$
Indeed $t=-px$ along the graph and the radial derivative of either coefficient equals $2l$ times itself. Contract the Hessian of $t+px$ against the two graph tangent vectors $\partial_x-p\partial_t$ and $\partial_\varphi$. Before division by the norm of the defining gradient, the two diagonal entries are
$$
 lA_*-p(A_*)_x/(2A_*)+2p^2 l,\qquad lG_*+p(G_*)_x/(2A_*) .
$$
The inverse induced metric has entries $q/r^2,1/G_*$. Thus
$$
 H=\frac{l(1+B_*)-2px/r^2}{\sqrt{B_*}},\qquad P=-2kB_*.
$$
The expressions extend to the poles. This calculation uses the full quadratic tilt correction. The coefficient of $p$ in $-D/(16\pi)$ at $(p,\tau)=(0,0)$ is $2\eta/3$, agreeing with (6).

[Exact checks](check.py) compare both contractions at 93 rational graph points. For $a=1/16$, $\eta=1/128$, $r=1001/1000$, $\epsilon=1/4096$, $\tau=\epsilon^2$ they enclose $r^2\int_{-1}^1(P^2-H^2)\,dx/8$ by rational interval arithmetic on 256 intervals per tilt, using $4B_*^3-(1+B_*)^2=(B_*-1)(4B_*^2+3B_*+1)$. In units of $10^{-9}$ the [outward bounds](check.txt) are $[-1419,-1165]$ and $[1124,1378]$. These are **local graph tests**. No explicit global cutoff or admissible interval for the small parameters of the DEC construction is inferred from those numbers.

## Attempts to defeat the global comparison

1. **Change the leaf normal.** At $R=1$, $H=-2a$, $z=-1$ also gives zero local defect. Replacing $z$ by $|z|$ in (12) would fail here. The positive factor in the restricted trace is $l=a$ on this leaf. An initial regression test incorrectly used $2a$ in its reversed-normal check. The corrected test agrees with the leaf formula and (12).
2. **Fit arbitrarily many sheets in the collar.** Averaging $z$ first would lose sheets of opposite orientation. In (11) the curvature-weighted unsigned area is bounded before invoking the Poincaré inequality. The negative trace-free contribution in the Gauss equation is controlled on $|z|\ge1/2$ by Bochner and elsewhere by the tilt cost. This excludes cancellation of an unbounded positive angular area by bending.
3. **Hide area near infinity.** The bound on $B$ outside has a weaker $R^{-4}$ term even when $z=0$. This is sufficient for the squared connection change in the auxiliary Euclidean metric. The diameter estimate is first relative to $\sqrt A$. The exterior divergence estimate is needed to make the diameter uniform.
4. **Insert a narrow spike.** Nonnegative intrinsic curvature and the global diameter and area bounds force a lower area bound for balls, which yields (16). The argument would fail for an uncontrolled negative intrinsic curvature.
5. **Use orientation or topology to assume a graph.** The ordered triple of signs $+,-,+$ has signed count one and multiplicity three. The quantitative cost comes from (17)–(18), not from a graph assumption. The estimates allow tiny folds. Neither pointwise injectivity nor a uniform gradient bound is asserted.
6. **Exchange the small parameters.** The intrinsic target shape and collar are fixed before taking $\lambda\downarrow0$. Even in the prolate example the gap need not be uniform as the ellipsoid becomes round. The local matching in §3 varies the companion metric, while the optimization in §§4–7 uses only the fixed spatial metric on the genuine-horizon side.
7. **Change what the test measures.** A trapped-surface detector using pointwise expansions has strictly more data than the pair $(h,m_H)$. A different quasi-local mass, a different class of surfaces or a requirement to enclose all sources can change the conclusion. The area-normalized class explicitly includes a boundary case, $F=1$, for which an admissible MOTS gives necessity. No failure of that implication is claimed in this case.

