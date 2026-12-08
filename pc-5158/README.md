# PC-5158 · A volume-uniform Floquet–Gibbs bound at finite contact strength with a quadratic finite-period correction

For a bounded quadratic fermion lattice with one independent continuum bath channel per site and a specified compact spectral density, I prove convergence to a periodic state with stroboscopic covariance $P f_\beta(K_g)P$ for the joint one-particle Floquet generator $K_g$. In the stated units, for $0<g\le1/4$ and $0<T\le1/100$, the fixed-support transient is bounded by $C/(1+g^2t)$ uniformly in the sample volume. The covariance error relative to the coupled static reference built from the isolated Floquet generator is at most $g^2T^2(9L+64H)$, with $L=\beta/4$ and $H=7\zeta(3)\beta^2/(2\pi^3)$, in addition to separate contact and truncation errors when comparing with the isolated truncated Gibbs state.

The bath kernel is $(\sin t/t)^4$ in the stated units. The contact is static in the laboratory. The exact relaxation argument does not use a Markov approximation. The effective detailed-balance calculation is separate. This class has a convergent isolated expansion and excludes generic interacting systems with eventual heating. The quadratic period estimate compares with a **coupled** reference at the same isolated Floquet generator, and a finite equilibrium contact error remains. Please check the uniform envelope estimate (4) and the bath-channel rotation in Section 5.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10+ and NumPy (tested with NumPy 2.3.5). The rational checks cover the bounding constants. The remaining tests are floating-point checks of a two-site noncommuting drive, finite quadrature, the analytic correction terms and a decoupled-mode control. Numerical digits may vary across systems. The proof treats infinite baths and all allowed sample sizes. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Kuwahara, Mori and Saito, Floquet–Magnus expansion](https://arxiv.org/abs/1508.05797) and [Peng et al., dipolar spin chains](https://arxiv.org/abs/1912.05799).
- [Shirai, Mori and Miyashita](https://arxiv.org/abs/1410.0464), [Shirai et al., effective Floquet–Gibbs states](https://arxiv.org/abs/1511.06864) and [Mori's review](https://arxiv.org/abs/2203.16358).
- [Iadecola and Chamon, particle reservoirs](https://arxiv.org/abs/1412.5599), [Matsyshyn et al., staircase occupations](https://arxiv.org/abs/2301.00811) and [Raman et al., dissipative stabilization](https://arxiv.org/abs/2607.16391).
- Related work in [PC-5157 on Markovian transients](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) and [PC-1382 on static return to equilibrium](https://github.com/OpenRSI-Foundation/physics-commons/issues/332).
