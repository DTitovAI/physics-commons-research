# Scope and independent lines of attack on the argument

This is an internal mathematical review. No independent validation or priority determination is asserted.

1. **Fixed background and normalization.** The negative self correction in (1) uses the actual count in the sector. Substituting the background mass changes the energy. The test code detects the substitution. Poisson intensity is one for all sectors even at density different from one. Its normalization produces the negative volume offset. Restricting a law to exactly the prescribed count gives the factorial-weighted integral.
2. **Unbounded count.** The smoothed plateau has an error proportional to the count plus the background mass. Absorb its count-dependent part before minimizing. After Young's inequality the tilt costs at most order $L^s$ plus a fraction of the quadratic term. Dividing by volume uses $s<d$. No estimate invokes a count cutoff.
3. **Retaining a penalty without double use.** Near equality of energy densities alone gives no rate for rare count sectors. Equation (5) omits the tail. Equation (8) uses only that omitted tail at each fixed cutoff with one coefficient valid for every cutoff. Interchanging the order of the two limits would lose the plateau estimate.
4. **Fractional labels and entropy.** Arbitrarily tiny continuous fragments would invalidate any uniform bound on the logarithm of their individual sampling densities. The injection sum is taken before the logarithm. Product domination for every subset cancels the normalization of each retained fragment. The entropy comparison uses a random reference retention pattern, so dependent rounding does not require a deterministically thinned Poisson reference.
5. **Coverage.** The stationary formula covers both fixed positive temperatures and minimization without entropy. Exact neutrality is enforced on the canonical sequence and a bounded count correction covers every grand volume. The proof does not treat a chemical potential growing with volume, $s=0$ in the grand ensemble, or a surface-order expansion. The moment bound is at scale $VL^s$, not a claim about fluctuations on scale $V$.
6. **Previous proof.** We checked the self split and corrected the Gaussian norm calculation for the finite-energy trial in the earlier confined construction. The old display by itself does not establish integrability below the Coulomb exponent. The corrected one does. Overlapping lattice and ensemble results are identified in Section 1.

The executable checks target finite identities and failure controls, including a normalized finite sector model. They do not validate lower semicontinuity, the limiting construction, or novelty.

### A second check of the leading equality

For the density conclusion alone another way to test the argument is to stop at one macroscopic Gaussian scale. First bound the mean count: for $t\in[L,2L]$ and observer at the origin, $\nu(G_t)\ge c_\omega n$ by confinement and $\lambda(G_t)\le \rho V$. Testing against the point at the origin gives $\mathcal L\ge c L^{-s}(c_\omega n-\rho V)_+^2$. Together with (1), nonnegative entropy and the linear tilt this yields $\mathbb E n=O(V)$ and $\mathbb E\mathcal L=O(V)$ for a bounded objective per volume, by absorbing the count above $2\rho V/c_\omega$ into the quadratic bound. On $t\in[TL,2TL]$ the unsmoothed total charge differs from $q(G_t)$ by at most $C_\omega(n+\rho V)/T^2$. Averaging with the scale weight and applying Cauchy–Schwarz now gives
$$
 \mathbb E|\Delta|/V\le C_\omega'/T^2+C T^{s/2}L^{(s-d)/2}.
$$
Take $L$ first and then $T$. This independently gives the neutrality input to Section 3 and kills the tilt in density. It does not replace the sharper argument for the rare-sector penalty.
