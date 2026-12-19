# A coil design and a four-current tolerance test

## Result for OpenPhysics-Bench 36

The [design](submission/coils.json) uses four independent order-16 curves and the four specified copies of each. On the unchanged two-resolution program with NumPy 2.2.6 the penalized rounded objective is **$Q=2.247474\,10^{-9}$**. It is 15.4781% below the task's frozen $2.659043\,10^{-9}$, at L3. This is a discrete vacuum-field result for one surface. No optimum, equilibrium, confinement, robustness to changing the shape, or continuum integral is asserted.

| Numerical check | Result |
|---|---:|
| Coarse $J$ | $2.225221362902284\,10^{-9}$ |
| Fine $J$ | $2.225221396741839\,10^{-9}$ |
| Total length upper estimate, four generators | 24.09851224 m or less |
| Peak curvature upper estimate | 5.217287 per m or less |
| Mean-square curvature upper estimate | 5.338932 per square m or less |
| Intercoil clearance lower estimate | 0.09511600 m or more |
| Boundary clearance lower estimate | 0.26063147 m or more |

Values are rounded conservatively for display. The geometry margins are small. The numerical bounds are from the [official output](check_output.txt). An independent field summation in [box.py](box.py) agrees in both nominal objectives to within $2\,10^{-20}$ absolute.

## 1. Optimization

Start from four tilted or radially displaced circles with sinusoidally varying centers. Use continuation in harmonic order $3,5,8,12,16$, then tighten independently chosen search margins. Optimize the residual vector with one component per surface node. Put $N_p=\sqrt{w_p/\sum w}\,n_p$, where $n_p$ is the unit normal. The component is $F_p=N_p\cdot B_p/|B_p|$. Common positive field scaling cancels. Current derivatives are linear before normalization.

For a point $X$ off a smooth filament set $r=X-\gamma$ and $K(r)=r/|r|^3$. Ignore the fixed prefactor for now. The variation in $\int\gamma'\times K(r)\,dt$ along the periodic displacement $v$ is
$$
\int\big(v\times DK\,\gamma'-\gamma'\times DK\,v\big)\,dt
=\int \left(\frac{3rr^\top}{|r|^5}-\frac{I}{|r|^3}\right)(v\times\gamma')\,dt .
$$
The first step integrates the term in $v'$ by parts. The second uses $u\times Mv+Mu\times v=(\operatorname{tr}M\,I-M^\top)(u\times v)$ and $\operatorname{tr}DK=0$. Include the current, transformation and sign of each copy. Project the field variation against $(N_p-F_p B_p/|B_p|)/|B_p|$ to form a row of the search Jacobian. We discretize this continuous derivative. It need not equal the derivative of a finite sum at finite resolution. A central difference at the circular start gave relative discrepancy $1.13\,10^{-10}$.

The solver minimizes a damped linearized least-squares model plus squared penalties on the negative parts of linearized constraints. A nonnegative dual active set handles the penalty terms. A weak speed regularizer helps with the tangential freedom. Local curvature maxima and stationary pairs of closest points on distinct smooth curves are updated between solves. At a smooth distance minimum we differentiate the distance at the current minimizing parameters. At multiple minima we include candidate active constraints. This local search can miss constraints. Only the separate full verifier, with chord corrections and derivative guards, decides admission. The last search margins were total length 24.0935, mean square 5.301, peak 5.204 and clearance 0.09516. They are internal soft targets. The upper and lower estimates in the table include the verifier's own guards.

## 2. Perturbation model

Keep every curve fixed. Multiply each **family** current by $1+d_i$, $|d_i|\le e$, including the first family. All four copies of a family retain their required relative signs. Divide all four currents by $1+d_1$ to restore the input convention, then let the evaluator set the flux. The common factor has no effect on the objective or on the final normalized field in real arithmetic. The check of relative currents and pre-normalization flux accounts for this division. This describes four independent errors before normalization, not sixteen independent errors or a perturbation of the Fourier coefficients.

## 3. A sufficient condition for the maximum to occur at a corner

On a fixed grid compute vector contributions $B_{pi}$ including nominal currents. In this section suppress the node index, put $b=\sum_i B_i$, $B=b+\sum_i d_iB_i$, $a=N\cdot B$, $c_i=N\cdot B_i$, $D=|B|^2$, and $t=|b|$. Define
$$
l=t-e\sum_i |B_i|,\quad u=t+e\sum_i |B_i|,\quad A=|N\cdot b|+e\sum_i |c_i|.
$$
Assume $l>0$ at all nodes. Since the flux scale cancels, the objective is the sum of $a^2/D$. Differentiating twice in just $d_i$ gives
$$
\frac{2c_i^2}{D}-\frac{8ac_i B\cdot B_i}{D^2}
-\frac{2a^2 |B_i|^2}{D^2}
+\frac{8a^2(B\cdot B_i)^2}{D^3}.
$$
Thus a uniform lower bound for the corresponding diagonal of the full objective Hessian is
$$
L_i=\sum_p \left(\frac{2c_i^2}{u^2}
-\frac{8A|c_i||B_i|}{l^3}
-\frac{2A^2|B_i|^2}{l^4}\right)_p .
$$
If all four $L_i\ge0$, the objective is separately convex. Fixing three coordinates permits replacing the fourth by an endpoint without decreasing the value. Repeating this argument shows that one of the 16 vertices maximizes it. The same conclusion holds for the worse of two grids when the test passes on both. The scalar penalty and ceiling are monotone. This proof in real arithmetic needs no joint convexity. The corners are useful even without a general maximization theorem, since a single admitted but worse corner refutes uniform improvement.

## 4. Cross-grid and admission diagnostics

Convexity alone does not imply agreement between resolutions. Write $d=e\,v$ and $w=(1,v_1,\ldots,v_4)$. With $R_p=(N_p\cdot b_p,e c_{p1},\ldots,e c_{p4})/t_p$, put $H=\sum R_p^\top R_p$. The proxy $w^\top H w$ freezes only the denominator. Its absolute deviation from $J$ is bounded by
$$
D_*=\sum_p(A_p/t_p)^2\big((t_p/l_p)^2-1\big),
$$
because $1-(t/u)^2\le(t/l)^2-1$. The difference between objectives is bounded by the entrywise absolute sum of the two matrices' difference plus the two deviations. A lower bound for each $J$ is $H_{00}-2\sum_{i>0}|H_{0i}|-D_*$ since the other quadratic block is positive semidefinite.

For flux contributions $\Phi_i$ use $\Phi_\pm=\sum\Phi_i\pm e\sum|\Phi_i|$, evaluated before resetting the first current. The difference uses the same absolute estimate on the **difference** of the coefficient vectors. Resetting divides both raw fluxes by the same positive number. Use $\Phi_-/(1+e)$ for the lower pre-normalization test. After normalization the pointwise magnitude lies between $0.08385727554\,l/\Phi_+$ and $0.08385727554\,u/\Phi_-$. Take minima and maxima separately on each grid. The analogous signed component bound applies on the cross section using the affine sum for $-B_y$. The script checks the relative-current limits, the normalized-current cap, section signs and the paired extrema using these bounds. Geometry is unchanged.

## 5. Observations and precision boundary

At $e=0.000260$ the smallest computed $L_i$ is above $0.000568$ on each grid. The estimated difference bound is below $4.60\,10^{-12}$ with $J>2.22\,10^{-9}$ by the proxy test. The worst sign vector on both grids is $(-,-,+,+)$. The [family-field calculation](stress.jsonl) is numerical, using binary64 operations without directed rounding. It supplies evidence for the sufficient conditions, not a validated global error analysis of the floating-point program.

We also ran the **unchanged** task checker separately on all 16 sign vectors at 260 ppm. All passed L3. The largest rounded $Q$ was $2.657247\,10^{-9}$. At 261 ppm the $(-,-,+,+)$ corner was admitted with $Q=2.660405\,10^{-9}$, above the frozen reference. See the [17 records](corners.jsonl). Thus the 16 tests and the 261 ppm counterexample are direct observations. The extension to the full 260 ppm box uses the analytical criterion with numerically evaluated coefficients. No exact critical tolerance is claimed.
