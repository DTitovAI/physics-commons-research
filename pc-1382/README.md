# PC-1382 · An interaction-orbital criterion for return to mean-force equilibrium, including a resonant lead contact

For a finite interacting fermion sample coupled to one lead, I obtain trace-norm return to the interacting equilibrium marginal from local preparations under an absolute-continuity condition and the explicit test $\rho(RL)<1$ on the interaction orbitals. For a single uncentered Hubbard orbital with one-sided return integral $I_f$, the sufficient scattering radius increases from $1/(54 I_f)$ in the specified earlier estimate to $1/(2 I_f)$, using a strict inequality. For a three-site spinful sample with hopping $J$ and contact $\lambda J$, this covers $3/4\le\lambda^2\le4/3$ including the two band-edge resonances at the upper endpoint, with $|U|\le J/5$ on the stated orbital or $|U|\le4J/15$ for the centered interaction.

PC-1382 requests sufficient hypotheses. The result is nonperturbative in the system–lead hopping. The residual interaction is bounded and subject to a smallness condition. The factor 27 compares the scattering conclusion with equation (1.15) for the same unit-orbital monomial, without asserting optimality, a change in the physical relaxation rate or the other fluctuation results of that paper. Please check the tail-diameter argument, the KMS identification and the threshold form factor.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Python 3.9+ suffices, with the standard library only. The replay bounds a rational function on 1,024 boxes, checks the threshold denominator, compares 36 spectral moments and verifies the constants in the interaction test. The moment test is auxiliary floating-point arithmetic. The uniform integral certificate is exact. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Trushechkin et al., Open quantum system dynamics and the mean force Gibbs state](https://arxiv.org/abs/2110.01671).
- [Roadmap on Quantum Thermodynamics](https://arxiv.org/abs/2504.20145).
- [Jakšić, Pautrat and Pillet, equations (1.13)–(1.16) and Theorem 1.6](https://web.ma.utexas.edu/mp_arc/c/08/08-115.pdf).
- [Cornean, Moldoveanu and Pillet, condition (SPv) and Theorem 3.1](https://arxiv.org/pdf/1305.4410).
