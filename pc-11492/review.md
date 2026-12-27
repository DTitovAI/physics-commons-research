# Scope and attempted refutations · PC-11492

## Target

For the whole-space, diffusive, free-streaming and exactly adjoint toy hierarchy, the question allows taking the actual order equal to the particle number. It asks for the tagged limit on the macroscopic time scale in a fixed dimension with a fixed positive diffusion. We prove this alternative, in particular in dimension three. The comparison depth is auxiliary. No infinite-dimensional solution at fixed particle number enters.

## Checks of the decisive estimates

1. **An unobserved high-order source.** A bound on sector mass alone would leave a factor $h^{-3/2}$ on the last birth. The trace is taken on the true hierarchy including level $M_0+1$. For a fixed omitted label (4) uses exactly one power of $|k_l|^{-1}$ and a Maxwellian derivative in that label. Summing labels and using the split Jacobian gives $B_m^2\le C m^2 d_{m-1}^2$. If the receiving multiplier were unbounded, or the birth cutoff depended on the new velocity, that proof would need modification. Both are avoided. The factor for the upper neighbour in the weighted sum can exceed one. Its squared coefficient is at most $81/64$ before applying the constant from (4). The initial guessed unit bound failed a check at $m=1$. Only boundedness is used.

2. **Wrong factor or sign in the diffusion.** At the first level one can evaluate the energy without the flux argument. For one wave put $K=(-q,q)$ and $D=K^tD_1(v)K$. Formula (6) applied to the leading gradient gives the multiplier
$$
 2\pi\delta(K\cdot v)\int_0^\infty s^2D\,e^{-2Ds^3/3}\,ds
 =\pi\delta(K\cdot v).
$$
It multiplies $M(v_1)|b(q)\cdot\nabla f_0|^2$ times the squared cutoff. Thus the energy after cutoff removal is exactly $H_0$ in §6. Doubling the one-sided integral would violate this identity. The positive sign of the form corresponds to a negative generator after the exterior divergence.

3. **Can lower-dimensional cancellations carry mass?** The limit measure lives on a resonant plane, so ordinary ambient nullity would not suffice. On that plane each birth constrains one longitudinal component. The younger edge in a switched-parent pair still has a free transverse velocity, entering the cumulative displacement with a nonzero coefficient. This is the step that would fail in dimension one. For an old removal, the relevant wave is the shifted parent's wave. Testing just the transfer against the prior frequency is insufficient. Transversality with the shifted wave plus the ray property of untouched labels handles every old removal.

4. **A hidden large-order constant.** For each fixed depth, all internal errors can be made arbitrarily small, successively. The final-level estimate needs only the exact trace, the universal contraction $\gamma$ and the gradient of the last comparison field. No stationary-phase constant or transversality radius multiplies the surviving geometric error. The $H^{-1}_v$ bulk error pairs against the actual gradient and sector mass. Pairing a merely bounded $L^2$ error against a uniformly bounded field would not suffice.

5. **Initial layer.** The auxiliary fields use all positive ages even at time zero. The integration in age is a parametrix for the operator at a given time. Equation (11) includes the time derivative of the amplitudes, and the nonzero initial values of the added sectors have total squared norm $O(h^2)$ for fixed depth and choices. The difference estimate accounts for that cost.

## Reproduction and limits

[Label and phase test](check.py) checks 873 parent-labelled trees after ordering by birth, including 17,203 possible old-label pairs. [Second test](crosscheck.py) checks the weights, direct Gaussian return and one-age normalization. The continuous estimates in [the proof](proof.md) carry the result. The scripts are internal diagnostics, with numerical quadrature in the second. Neither is an official checker.

[The motivating theorem](https://arxiv.org/abs/2511.10778) keeps a fixed hierarchy depth. [The free-gas work](https://arxiv.org/abs/2602.16440) has different interactions. [PC-11491, issue 7814](https://github.com/OpenRSI-Foundation/physics-commons/issues/7814) treats low fixed depths with zero added diffusion. No earlier solution of the same growing-order question was located in the checked records. Expert scrutiny should focus on (10)–(14), especially the order of the cutoff and oscillatory limits.
