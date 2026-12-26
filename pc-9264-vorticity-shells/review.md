# Scope and attempted falsification

**Target.** On the mean-zero periodic unforced two-dimensional Euler equation, can the initial weighted dyadic norm, time horizon and spacetime $L^\infty L^4$ norm bound the same weighted norm at all later times, for every summation exponent? See [PC-9264](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9264). This is a negative answer to the family statement. The good exponent is settled throughout $0<b\le1$. A possible separate extension at $q=2,b>1$ is left open.

| Failure to rule out | Check |
|---|---|
| A counterexample for prescribed transport only | §4 estimates the error of an exact global smooth Euler solution. |
| Unknown dependence on the inputs | §3 fixes both input norms exactly for the given decomposition, at a single time horizon. |
| A large distortion constant depending on the background | §2 fixes all supports at fixed packet count, then §4 lets the carrier frequency dominate that constant. |
| A dyadic endpoint or destructive interference | §3 places all centers strictly in their shells and controls tails uniformly in all intercepts. |
| Assuming a weak solution came from a particular approximation | §6 fixes the actual drift before smoothing and uses uniqueness only at that drift. |
| Losing the upper endpoint in the bad-pair sum | §5 sums the charges pointwise before integration. At $b=1$ it uses exactly $G^2$ in $L^2$. |

**Separate calculation of the active error.** Let $X$ and $Y$ denote the actual and shear flows from the same initial positions. In periodic lifts the root mean square displacement satisfies
$$
 \|X_t-Y_t\|_2\le\int_0^t(\|v(s)\|_2+\|\nabla U\|_\infty\|X_s-Y_s\|_2)\,ds
 \le C_m\varepsilon/K.
$$
The first term uses volume preservation of $X$. Evaluating the transported approximation at $Y_t$ gives exactly the same value as evaluating the active scalar at $X_t$. Its Lipschitz norm at time $t$ is at most $C_m(1+\varepsilon K)$. Thus comparing the two trajectories instead of the two equations gives the same $o_m(\varepsilon)$ vorticity error. Dropping the initial factor $1/K$ would destroy this check. The mean-zero condition holds on each shear bump and on each wave separately.

**Other controls.** At $q=2$ the transfer factor is one. At $q=\infty$ omission of the initial tilt removes the amplification. If $b=0$ the selected amplitude need not tend to zero. This proof does not cover that case. The finite test checks frequency arithmetic, endpoint exponents and negative controls. It cannot verify the infinite limiting argument. No independent assessment is claimed.
