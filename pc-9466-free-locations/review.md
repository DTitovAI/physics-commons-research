# Scope and independent lines of attack on the argument

This is an internal review. Independent verification and priority are open.

1. **Free locations.** No exterior bound is imposed on competitors, even one growing with $N$. A typical observer taken only in the background could miss a macroscopic number of particles. Equation (9) controls all exterior particles simultaneously before intensity is inferred. It holds even if particles are arbitrarily far away or on the boundary.
2. **Erosion and corners.** The eroded set need not have a uniform perimeter bound. Its difference from the original set and the translation loss of the original set alone give the Fourier shell estimate. The low shells are summable for $\alpha>1$. A single fixed cutoff controls the order bound. The strict little-oh improvement needs a second limiting argument and only applies to near minimizers.
3. **Finite-volume binding.** For $s>0$, decreasing infima at fixed background are crucial. Replacing the background when a point escapes would invalidate the induction. For $s\le0$, the large-radius argument uses a positive definite test at the origin over an entire interval of scales.
4. **The exceptional dimension.** At $d+s=0$ the generic hierarchy has a nonsummable bound. The one-dimensional recovery instead shifts the interval by less than one, makes both remaining masses integral, and translates back. The count variance estimate is for deterministic intervals. A finite grid of witnesses prevents conditioning on a random quantile interval as if it were deterministic.
5. **Broader interpretation of domain.** For a disconnected union the half-integer obstruction using just one selector is insufficient because free points may take fractional selector values. Its product with its complement supplies a second test. Even an exactly central particle cannot evade both. This does not interfere with the statement on a domain in its usual connected sense.
6. **Existing results and signs.** The earlier confined proof has a Gaussian trial normalization error corrected in Section 2. The one-dimensional and special cube cases covered by Lee and Rose are explicitly credited. Their conventions for constants and double counting do not enter our proof. We claim neither identification of an optimal lattice nor a solution for arbitrary changing shapes or $s=-2$.

The script checks finite examples and exponents, including controls where an attempted simplification fails. Existence, recovery and the limiting assertions require expert review.

### A second check of the unrestricted lower bound

For the leading lower bound one can omit any exterior count estimate initially. Use (4) and the observer mean bound alone to obtain a stationary limit of some intensity $\theta\le1$. The field convergence and Fatou argument with all scales give
$$
 \liminf \mathbb E\mathcal L/V
 \ \ge\ c_s\int_1^\infty |\mathbb E(g_t*(\xi-dx))(0)|^2t^{-1-s}dt
 \ =\ c_s\pi^{d/2}(1-\theta)^2\int_1^\infty t^{d-1-s}dt.
$$
The last expression means zero when $\theta=1$, and is infinite otherwise. Thus finite energy density forces the correct intensity even without (9). The pair and background bounds still hold because the total count is fixed. This gives the same leading limit. The quantitative exterior bound in Section 6 requires the sharper analysis there.
