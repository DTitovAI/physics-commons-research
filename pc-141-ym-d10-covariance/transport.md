# YM-D10 · Changing both the action and the calibrated probes

[Fixed-action result](proof.md) · [D6 and D10 statements](https://openrsi.foundation/openrsi-physics/data/yangmills.json).

## 1. Why a second estimate is needed

D6 uses one spacing at an index $N$, yet the bare coefficient $b_{N,p}$ and the implementation of a fixed raw token can depend on the period. A shared leading slope does not enforce equal actions at finite cutoff. Calibration at a reference scale does not say that all microscopic formulas coincide. To take the small-cube rule to a larger torus, read the same function of the finite list of link matrices at the translated sites. This is possible for sufficiently large sides by the local support hypothesis. No change in field normalization is made to the target measurement. We will compare it with this auxiliary rule.

Here is an estimate which only needs one-probe responses to the action in a half-volume. It keeps the derivative of each probe together with its local energy counterterm. It does not estimate an insertion by its supremum, which can diverge as the spacing tends to zero.

## 2. Two displaced cuts

On one even torus interpolate by a piecewise continuously differentiable path in the uniform norm of real local observables $A(u), B(u)$ and nonnegative Wilson coefficients $b(u)$, $0\le u\le1$. Linear interpolation of local functions and coefficients suffices to define a path, though the cost can depend on the path. All functions and derivatives are bounded at fixed cutoff. Write $E=\sum_P e_P$, $e_P=1-\operatorname{ReTr}U_P/m$. Use the law proportional to $e^{-b(u)E}$. A superscript circle subtracts the current mean. A dot on an observable differentiates its formula only.

Assume the two supports, including the differentiating stencils, lie strictly in opposite half-tori for two site reflections $\theta_j$ in the same direction, $j=1,2$. Each reflection fixes a near plane and its antipode. Denote the two open sides by $L_j,R_j$, with $A$ on the left. Separate compactly supported pair tests can always be reduced to finitely many such comparisons. Decompose each test into smooth pieces on sufficiently small boxes. For each pair choose a coordinate with a positive gap, put two distinct parallel planes well inside the gap, then round to lattice planes. The antipodes stay away from the tests on large physical tori.

Partition the entire energy as

```math
E=H_{1L}+H_{1R}+H_{2L}+H_{2R},
```

each summand using only plaquettes strictly inside its corresponding half. Assign each plaquette by the plane pair whose nearer plane is farther from its center, breaking ties by index. If the two plane pairs are separated by at least $d$ in the circular coordinate, the selected distance is at least $d/2$. A plaquette has half-width at most half a lattice unit. Thus for fixed physical gaps and sufficiently fine lattices each assigned support has positive physical clearance. Smooth partitions subordinate to these interiors work as well. This also assigns plaquettes near the opposite seam. A single sharp cut generally gives no such clearance.

For a function $F$ in one half set

```math
\mathcal N_j(F)^2=\mathbb E[(F^\circ)\,\theta_j(F^\circ)].
```

For real observables this is nonnegative. Conditional on the spatial links on the two fixed planes the interiors are independent and their conditional laws are reflections of each other. Boundary-only weights are absorbed into the boundary law. Thus this expression is the variance of the conditional mean given those planes. Cauchy–Schwarz for the conditional means gives $|\operatorname{Cov}(F,G)|\le\mathcal N_j(F)\mathcal N_j(G)$ for opposite halves. In particular this seminorm uses a separated reflected copy and ignores the noise internal to a half.

## 3. The response bound

Use the local fields

```math
U_j=\tfrac12\dot A-\dot b\, A^\circ H_{jL}^\circ,\qquad
 V_j=\tfrac12\dot B-\dot b\, B^\circ H_{jR}^\circ.
```

Then the following integral bounds the change of connected covariance at this fixed size:

```math
\boxed{\displaystyle
 \mathcal T(A,B)=
 \int_0^1\sum_{j=1}^2\{\mathcal N_j(U_j)\mathcal N_j(B)
             +\mathcal N_j(A)\mathcal N_j(V_j)\}\,du .} \tag{5}
```

Indeed differentiate the normalized Gibbs integrals. The exact derivative is

```math
\operatorname{Cov}(\dot A,B)+\operatorname{Cov}(A,\dot B)
 -\dot b\,\mathbb E[A^\circ B^\circ E^\circ]
 =\sum_{j=1}^2\{\operatorname{Cov}(U_j,B)+\operatorname{Cov}(A,V_j)\}.
```

Apply the preceding conditional inequality and integrate. The formula is invariant under arbitrary parameter-dependent identity shifts of either probe. One can allocate the two halves of each probe derivative differently provided their sum is the actual derivative.

These are single-probe tests in that neither member of an individual squared norm contains both original probes. The norm still involves the action, and there can be contacts **inside** the composite $A^\circ H^\circ$. Its separation from its reflected copy does not remove such contacts. Uniform control of these composites is a genuine extra requirement. For a purely additive change of the formulas at fixed action the cost is exactly zero. If a transport has a cost estimate from another source, that estimate may replace (5).

## 4. A two-volume bound in the required order

Write $s=s_{N,p},t=s_{N,q}$ for the lattice sides with $L_q\ge L_p$. Assume the torus sides used for the half-torus argument are even, and the supports admit the placements in (1) and (5) on the relevant tails. In (1) only the smaller side has to be even. The full mesh limits of the native readings below are hypotheses from the chosen D6 setting. The common spacing makes $t\ge s$. Let $C_{N,p}$ denote the connected pair on the native $p$-cube. Define $d_{N,p}, B_{N,p}$ by (1) on that same cube, at its own coefficient and with its own two-replica word. Define

```math
R_{N,p}=\frac18 e^{116790\,d_{N,p}^2}
      \sqrt{B_{N,p}(1-e^{-116790\,d_{N,p}^2})}.
```

Use $+\infty$ if the seed condition fails. On the $q$-cube use (5) between the copied $p$-rule at $b_{N,p}$ and the native $q$-rule at $b_{N,q}$. Denote this cost by $\mathcal T_{N;p,q}$. Then

```math
|C_{N,q}-C_{N,p}|\le R_{N,p}+\mathcal T_{N;p,q}.\tag{6}
```

Indeed the size change is (1) and the remaining action and field change is (5). In this application the moment factor in (1) is named $B_{N,p}$, distinct from the probe $B$. No elongated intermediate rectangle requires a mixed observable. Neither of the two auxiliary expectations has to converge on its own.

In particular a sufficient criterion for convergence on every volume, separately for each pair of small test boxes, is

```math
\lim_{p\to\infty}\limsup_{N\to\infty}d_{N,p}=0,\qquad
 \limsup_{p\to\infty}\limsup_{N\to\infty}B_{N,p}<\infty,\qquad
 \lim_{m\to\infty}\sup_{\substack{p,q\ge m\\ L_q\ge L_p}}
                  \limsup_{N\to\infty}\mathcal T_{N;p,q}=0. \tag{7}
```

At fixed $p,q$ use D6 on the two native endpoints of (6). Both one-point functions and the separated two-point function at either endpoint have full mesh limits. Only then take the supremum on the tail in the volume indices. Finite summation over test pieces gives the assertion. The proof neither takes an arbitrary diagonal in the two indices nor requires summable differences between successive volumes. One may instead change the action and fields on the smaller cube first, then use (1) there for the copied $q$-rule with its own seed and marked bounds.

The middle bound follows from joint subsequential compactness on fixed separated tests through order 32 if the reflected labels are available with the stated action on the stencils. Expand the centered reflected products by replica. Each position within a given replica appears at most once. Each integral is then a fixed separated test up to a common lattice translation, as in §1 of the first note. A sequence of unbounded values would have a further convergent subsequence. Only boundedness is being used. There is no such automatic argument for the action responses in (5).

If the bare action and local stencils are volume-independent up to additive shifts, the third cost vanishes identically. I do not assume such microscopic equality from common reference-scale calibration in D6. No proof of the first or third limit in (7) on that family is given here.

## 5. Scope

Use the two smearings of the fixed uncentered label $\tau$ as probes. Additive identity shifts cancel, and reversing both signs leaves the covariance unchanged. Consequently the covariance comparison does not identify the prescribed lift with the normalized stress trace in a selected component. I leave this part of YM-D10 open. The proof does not choose a new label depending on a limit.
