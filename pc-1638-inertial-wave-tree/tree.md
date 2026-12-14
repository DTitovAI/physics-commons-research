# A scale-spanning inverse input with no forcing at intermediate nodes

Use [the isolated resonance geometry](geometry.md). Fix $0<\eta<1/10$. The ideal root has length one and a fixed tilt $0<\mu\le1/20$. Each active node of length $b$ in $(\eta,1/\eta)$ splits by (1). Stop at the first exit or on reaching a depth $d$. Call exits at the two ends low and high leaves, and call unexited depth-$d$ nodes unfinished. Choose the parameters with the generic properties there. The following estimates do not use any uniform lower bound on nonresonant gaps.

## 1. Power transport

Set $p_{\rm root}=1$. Give the two children $a,c$ of node $k$ powers $p_a=f p_k$, $p_c=g p_k$. The identity $f\alpha+g\beta=1$ conserves both the sum of powers and their length-weighted sum. In particular the high exits have total power at most $\eta$. This is helicity accounting for the positive-helicity carriers.

Strict concavity of the square root gives a uniform $\chi<1$ such that
$$
      f\sqrt\alpha+g\sqrt\beta\le\chi .
$$
For an explicit value, on $[0.64,1.48]$ the second derivative of the square root is at most $-1/8$. The weighted variance of the two lengths divided by the parent length is $fg t^2\ge0.24(0.70)^2$. Thus one may take $\chi=0.993$. The unexited power at depth $n$ is at most $\eta^{-1/2}\chi^n$, by summing $p\sqrt b$ on the continuing branches. At depth $d$ the total input delivered to low exits is at least
$$
                      1-\eta-\eta^{-1/2}\chi^d .                     \tag{5}
$$
This stopped binary process is just a way to assign powers. It does not assume random phases or stochastic closure.

## 2. A reference array realizing all the powers

Use $A_k=U_k(p_k/b)^{1/3}$ in modulus, starting with $A_{\rm root}=1$. Choose both daughter multipliers to be
$$
       U_a=U_c=(2t|G|U_k)^{-1/2}
                         \big(\alpha\beta/(fg)\big)^{1/6}.
$$
Then $2bt|G||A_k A_a A_c|=p_k$. The absolute logarithms of $U$ satisfy the bound $|\log U_{\rm child}|\le C+\tfrac12|\log U_k|$. Thus all are bounded and bounded away from zero. At each split choose phases making $G\bar A_k A_a A_c$ negative real. This specifies the phase sum of two new coefficients. It can be done from the root downwards.

At this reference array (4) acts along each coefficient with signed scalar multiple $-p_k/(2|A_k|^2)$ on the parent and $p_i/(2|A_i|^2)$ on each child $i$. Thus the terms cancel at every interior vertex. Apply a constant root amplitude force $1/2$ and a linear drag
$$
               D_i=p_i/(2|A_i|^2)
$$
only on the two sets of exits. It is nonnegative and bounded by $C_\eta$ independently of depth. The drag can be a smooth radial multiplier agreeing at the finite set of carrier lengths, supported below $2\eta$ and above $1/(2\eta)$. Indeed all lengths are distinct, and disjoint small bumps suffice. In the rounded system choose the bumps with a plateau around each ideal exit length. We choose a drag for the experiment. This is not a theorem for any preassigned sink.

The reference is an exact equilibrium of the resonant equations if one also damps unfinished tips by their corresponding $D_i$. We do **not** put that interior damping in the main evolution. Instead the unbalanced amplitude derivative at a tip is bounded by $C_\eta p_i^{2/3}$. The norm across tips in $\ell^3$ is at most $C_\eta(\eta^{-1/2}\chi^d)^{1/3}$, since $\sum p_i^2\le\sum p_i$. The extra term tends to zero also in $\ell^2$, by summing $p_i^{4/3}$.

## 3. An interval of any prescribed duration with only the exterior sinks

Run the finite resonant differential equations (4), summing contributions of every incident triangle with the force and **only exit** drag, starting from the reference array. The norm of the reference in $\ell^3$ is bounded by $C_\eta$ uniformly in $d$: its cube is bounded by a constant times $\sum p_i/b_i$, all lengths are at least $0.64\eta$, and the sum of powers over all generations is at most $1+\sum_{n\ge0}\eta^{-1/2}\chi^n$. The $\ell^2$ norm need not be bounded in depth.

Every vertex participates in at most two triangles. On a fixed $\ell^3$ ball the vector field is Lipschitz in $\ell^3$ with constant depending only on the ball and $\eta$. Expand each product difference, bound one factor by its maximum and sum the cubes using the bounded multiplicity. The coefficients in (4) are bounded by $C_\eta$. On every fixed interval $[0,T]$ the resulting solution thus stays within
$$
                C_{\eta,T}(\eta^{-1/2}\chi^d)^{1/3}                  \tag{6}
$$
of the reference in $\ell^3$ for sufficiently large $d$. Apply Gronwall until this quantity reaches one, then choose $d$ so it remains smaller. This uses a bound independent of dimension. No stability for all times at fixed depth is claimed.

The total resonant nonlinear input into **any subset** of carriers varies by at most $C_\eta$ times this norm difference on that ball. Indeed it is a sum of signed cubic products with bounded multiplicity, so use the three-factor Hölder inequality. At the reference it equals the sum of the powers of the terminal nodes in the subset minus one if the root is present. Consequently, on $[0,T]$, every subset containing all low exits, excluding the root and all high exits, receives between
$$
              1-\eta-\eta^{-1/2}\chi^d-o_d(1)
              \quad\text{and}\quad 1+o_d(1) .                         \tag{7}
$$
The root input and total low-exit dissipation are also within $o_d(1)$ of their reference values. For the latter, the $\ell^{3/2}$ norm of the reference-weighted linear derivative has entries of order $p_i^{2/3}$ and is bounded since $\sum_{\rm exits} p_i\le1$. The quadratic error term uses $\sum D_i^3\le C_\eta \sum p_i$. This avoids a dimension-dependent estimate on the kinetic energy.

The construction uses the Euler triad equations rather than an extra phenomenological rule for how a wave splits. [The full-equation argument](proof.md) shows why the other interactions do not destroy this finite-time result. The exit drag and initial phases are designed in advance. We have proved no statement about attraction of the reference state from noise.

## 4. A tunable example with an explicit limiting split

For the scalar transport take $q=29/20$, $\alpha=1/q$, $\beta=q$, $f=q/(1+q)$, $t=q-1/q$. These parameters lie strictly inside the allowed rectangle. At an integer level $m$ use $\eta=q^{-m+1/2}$, taking $m$ large. Without a depth stop the first exit lengths are $q^{-m}$ and $q^m$. The continuing power tends to zero by the square-root estimate. Its first moment in length tends to zero too since the length is bounded on the unexited paths. If $P$ is the limiting fraction at the low end, the conserved first moment gives
$$
         P q^{-m}+(1-P)q^m=1,\qquad P=\frac{q^m}{1+q^m}.
$$
This equal-step example by itself can repeat lengths and is only a scalar calculation. For a fixed finite depth all stop decisions have strict margins since the boundaries are at half steps. The generic construction of [Section 2](geometry.md) permits arbitrarily small independent perturbations of each split. They preserve the stopping decisions and approximate all powers as closely as desired. Hence the fraction just computed is a limit of the physical constructions with any prescribed finite duration. For example, for $m=12$ it is about $0.988556$ and for $m=20$ about $0.999408$. These are model power budgets, not measured universal fractions in a turbulent flow.

At fixed $m$ one can in fact choose the same radial **support bands** as the perturbations vary. The radial multipliers inside those bands still depend on the chosen tree. The number of waves, required periods, rotation rate and the energy needed in the initial data have no useful uniform upper bounds in this limit.
