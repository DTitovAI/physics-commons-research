# A posteriori intervals for the infinite stationary system

PC‑1640 · Verification supplement to [the exact one-way family](proof.md)

We give a finite certificate for a cutoff in the **infinite** scalar system, without needing to integrate in time or extrapolate the uncomputed modes. This part applies to equal diffusivities and one-way shear, not the coupled extension. Put $F=1$, $B_y=1/2$, $B_x=0$, $B_y/|B|=3/5$, $\nu=s^{-3}$ for $s=8,16,32$. Keep the vertical input $\mathcal I>0$ arbitrary. These parameters fix the sine amplitude $A=(1+\nu^2)^{-1/2}$. Write $e_0$ for a unit impulse at the carrier.

On the two-sided integer frequency lattice the real generator for (1) is
$$
 (Lv)_n=-\nu(1+n^2)v_n+\tfrac A2(v_{n+1}-v_{n-1}),\quad S(t)=e^{tL}.
$$
For any set $J$ of modes, the integrated dissipative quadratic form
$$
 \langle v,C_Jv\rangle=\int_0^\infty 2\nu\sum_{n\in J}(1+n^2)|(S(t)v)_n|^2\,dt
$$
defines an operator with $0\le C_J\le I$ by the energy identity. For a finite real symmetric matrix $X$, extended by zero to the full lattice, define
$$
 R=LX+XL^*+e_0e_0^* .
$$
The normalized dissipated fraction in $J$ from the unit impulse differs from the finite sum $2\nu\sum_{n\in J}(1+n^2)X_{nn}$ by $\operatorname{Tr}(C_J R)$, bounded in modulus by $\sum_{ij}|R_{ij}|$. Indeed integrate the derivative of $S(t)XS(t)^*$ and use decay at infinity. The identity can first be tested against the finitely supported diagonal dissipation weights, then extended to $J$ using the energy bound and the finite rank of $R$. In particular $X$ need not be positive, and there is no untested boundary condition at the edge of the finite matrix. If $X$ is supported through $N$, $R$ is supported through $N+1$, including both exterior rows and columns.

The included matrices specify $X$ by integer entries divided by $2^{56}$. The optional floating-point generator uses a Cayley iteration. The verifier uses a rational interval for $A$ of width $2^{-92}$ from the integer square root of a scaled rational. Each entry of $R$ is affine in $A$, so the sum of endpoint maxima is a valid uniform error. To replay only the integer verification, in this folder run

    python3 -I -B certify.py --verify

There is no dependency for the verification beyond Python's standard library. Regeneration without the flag needs NumPy and can change the last rounded digits of the trial matrix. The verified intervals are in [the transcript](certificate.txt). They also enclose any additional cutoff using the same diagonal and residual bound after applying the corresponding frequency mask. For a joint **energy** bin, apply the same argument with test weights divided by $2\nu(1+n^2)$. Its error per unit input is at most the same residual bound divided by $2\nu\min_{n\in J}(1+n^2)$ for nonempty $J$, since the positive test is bounded by that multiple of the dissipative test.

For example $s=16$ and $K=8$ give, rounding outward,
$$
 0.474727 < \Pi_\parallel(8)/\mathcal I < 0.474729,\qquad
 0.730570 < \Pi_\perp(8)/\mathcal I < 0.730572.
$$
The two masks here are $9n^2>25K^2$ and $25+16n^2>25K^2$, respectively. These fractions may sum to more than one because a mode can be outside both cutoffs. Their difference counts the dissipative mass in the band selected by only the perpendicular mask. They are fractions of the input into the transported component, not of the additional horizontal forcing that balances its own dissipation.
