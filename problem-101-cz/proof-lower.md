# Exclusion of every duration through 7.61131

Let $S=T\Omega_{\max}$ and $H=761131/100000$. This is a lower bound for the single shared, measurable drive of modulus at most one under perfect blockade. There are no pulse smoothness, finite bandwidth or piece-count hypotheses.

## 1. Polynomial verification implies the bound

Use $A_k$ for the computational amplitude and $E_k=i b_k/\sqrt{k}$ for the excited coordinate in sector $k=1,2$. Both sectors start at $(1,0)$. In normalized time,

$$
\dot A_k=-k uE_k/2,\qquad \dot E_k=\bar u A_k/2,\qquad |A_k|^2+k|E_k|^2=1.
$$

At an exact CZ the sectors end at $(z,0)$ and $(-z^2,0)$ for some $|z|=1$. Suppose a gate of length $S\le H$ exists. Append zero drive to reach $H$ with this endpoint. Since $|\dot E_k|\le 1/2$, both $|E_k|\le s/2$ and $|E_k|\le (H-s)/2$ hold at every time $s$ of the padded trajectory.

The [certificate](submission/certificate.json) partitions the horizon into 16 equal cells of width $h=H/16$. Write $\xi$ for time measured from the left end of the cell, divided by $h$. The file supplies a real polynomial $V_j(x,\xi)$ per cell, with state $x=(A_1,E_1,A_2,E_2)$ and conjugates implicit. The exact checks verify the following three statements.

1. The polynomial $-h^{-1}\partial_\xi V_j-D_x V_j f$ is nonnegative at unit drive on the state spheres throughout the cell, subject to the two endpoint population bounds above. Here $f$ is the full real velocity, including the conjugate equations.
2. Every join has $V_j(x,1)-V_{j+1}(x,0)\ge0$ on the whole state space.
3. The final value on the full CZ circle exceeds the initial value by at least $27941379419041/2^{62}>0$.

For each admissible state and time the expression in item 1 is affine in the real and imaginary drive components. The disk is the convex hull of the unit circle. Hence the same inequality holds for every allowed drive, including the zero tail. The chain rule holds almost everywhere for the absolutely continuous trajectory. Integrating over each cell and summing the downward jumps gives an endpoint difference at most zero, contradicting item 3.

## 2. Checking the polynomial inequalities

Each drift proof subtracts squares $|P|^2$ multiplied by one of the following nonnegative factors on the hypothetical trajectory,

$$
1,\quad \xi(1-\xi),\quad s^2/4-|E_k|^2,\quad (H-s)^2/4-|E_k|^2 .
$$

Join proofs only use the first factor. There are 18,208 drift squares and 947 join squares. The individual polynomials have real coefficients with common denominator $2^{62}$. A reduced residual $c_0+\sum_{m\ne 1}c_m m$ is certified by the rational inequality $c_0\ge\sum_{m\ne 1}|c_m|$. Indeed each surviving monomial has modulus at most one. Reduction uses the two norm equations and $u\bar u=1$ for drift checks. For the terminal test, direct substitution leaves a Laurent polynomial in $z$. The same absolute coefficient test verifies the separation uniformly.

[Independent replay](audit_lower.py) computes the derivative from the two differential equations, pairs conjugate products, eliminates one ground pair at a time, evaluates every join, and checks the terminal phase. Its [exact report](audit_output.txt) gives strictly positive minimum drift and join margins, both exceeding $6\cdot10^{-6}$. The endpoint gap is $27941379419059/2^{62}$. The replay is specialized to this real-coefficient witness. The unmodified upstream verifier also checks the required input format and budgets.

## 3. Constructing the witness

The search used physical coordinates $X_k=\sqrt{k} E_k$. We optimized among real parts invariant under the phase transformations $(A_k,X_k)\mapsto e^{ik\alpha}(A_k,X_k)$ and $X_k\mapsto e^{i\beta}X_k,\ u\mapsto e^{-i\beta}u$. The first acts on equivalent initial phases and preserves the endpoint relation. Restriction to this family is only a search choice. All inequalities above are checked directly.

Let $M$ flip both coordinates of sector two. Time reversal combined with $M$ sends a solution to one driven by $-u$ in reversed order. A convenient ansatz is $V(H-s,Mx)=-V(s,x)$ before final scalar adjustments. This permits a half-horizon search with a separate midpoint join. The full reflected polynomial list is supplied, so the verifier need not assume that the physical pulse is symmetric.

We used state degree at most six and time degree eight in a Bernstein basis. For each phase-charge pair the unguarded Gram basis consists of state monomials through degree three, optionally with one conjugate drive, times the five degree-four Bernstein functions. The interval term uses degree three in time. Population multipliers in the first two cells and their reflections use state degree at most two and time degree three in their factors. Joins use state factors through degree three. Independent left and right traces permit sign-definite jumps, including at the midpoint.

For numerical conditioning the search bounds $1-dW/ds$ from below by zero and seeks endpoint gain greater than $H$, capped at $H+0.12$. Subtracting the clock from $W$ converts this to separation. A primal-dual semidefinite iteration with Nesterov–Todd scaling supplied a candidate at index 58. The search transcript reports approximate iterates and does not certify a sign. A weighted least-squares correction reduces the polynomial mismatches. Small diagonal repairs use the even and odd terms of $(\xi+(1-\xi))^{8}$ and the sphere identities to represent constant slack. The program folds redundant Gram blocks into larger ones when their real pair products coincide, expands into local powers, factors the blocks and rounds coefficients to dyadic rationals.

The last step [balances exact residuals](balance.py). Let $d_j$ and $q_j$ be the signed scalar slack of each drift and join after the absolute coefficient test, and let $e$ be the certified endpoint difference before subtracting the requested margin. Adding $a_j+b_j\xi$ to each cell changes these to $d_j-b_j/h$, $q_j+a_j+b_j-a_{j+1}$ and $e+a_{\rm last}+b_{\rm last}-a_{\rm first}$. Thus

$$e+\sum_j h d_j+\sum_j q_j$$

is invariant. This permits a small positive budget to be shared across all conditions using rational affine shifts. The final file is rechecked from scratch. No tolerance for a negative residual is used.

## 4. Why a minimum exists

The [upper certificate](proof-upper.md) gives a nonempty feasible set below 8. For a minimizing sequence, pad the pulses with zero drive to length 8. The spinors are uniformly bounded and equi-Lipschitz. Extract a uniformly convergent subsequence of trajectories and a weak-star convergent subsequence of the bounded controls in $L^\infty([0,8])$. The latter extraction is sequential on bounded sets since the predual $L^1$ is separable. The limit control remains in the closed unit disk almost everywhere. In the integral equations, uniform convergence controls the error from replacing the spinors by their limits, and weak-star convergence then passes each remaining term to the limit. The target circle is closed and the durations converge, so the limiting trajectory reaches it at the infimum. The strict exclusion at $H$ therefore applies to the minimum itself.
