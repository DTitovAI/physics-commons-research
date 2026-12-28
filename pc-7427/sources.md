# Scope and prior work

The [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7427) asks for coincident operational bounds for the **same specified channel**. The [public catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and the distributed task PC-007427 agree on this target. We give a theorem for (1)–(2) of [the proof](proof.md). A physical channel with different losses, noise, receiver or launch constraints is a different problem.

## Closest comparison

[Bo Chen, submission 10768](https://github.com/OpenRSI-Foundation/physics-commons/issues/10768), revision `6bf08616b0e7dabf2434288be9e452b1b5125bea`, [distributed link](https://github.com/bochencs/pc7427-dispersive-nonlinear-fiber-shannon-limits/blob/6bf08616b0e7dabf2434288be9e452b1b5125bea/DISTRIBUTED.md) and [lumped link](https://github.com/bochencs/pc7427-dispersive-nonlinear-fiber-shannon-limits/blob/6bf08616b0e7dabf2434288be9e452b1b5125bea/LORENTZIAN.md). His (D1) uses a bounded dispersive multiplier. Sections 4–5 of the distributed manuscript and (L16)–(L17) of the lumped one supply the underlying idea of aperture trimming, dilation, noise completion and a clipped-density comparison for coding under a mean-only constraint. Our argument explicitly uses that strategy. The optional purely quadratic first section at (L19) references an additional deterministic local map estimate for a different link.

Here the generator has symbol $-(a+iD)\omega^2$ with positive $a$. No projection suppresses spectral broadening inside the physical channel. The skew second derivative is unbounded and so is the spectral loss. The latter is a physical restriction and supplies the local dissipation in (6). Our claim concerns **this** distributed stochastic evolution. It does not subsume Chen's results at ideal detection, for all receive slots or for a purely dispersive bounded generator. The main differences are in (9)–(14), the full-band polynomial cutoff in (19)–(20), and the two moment certificates. The numerical examples for the two links are not a performance comparison.

The neighboring submissions [11079](https://github.com/OpenRSI-Foundation/physics-commons/issues/11079) on shaping gain and [11089](https://github.com/OpenRSI-Foundation/physics-commons/issues/11089) on a multi-user region have different objectives. The submission comparison used the issue texts.

## Research background

* [Mitra and Stark](https://arxiv.org/abs/physics/0011016) discuss nonlinear limits in optical communication. [García, Ghozlan and Kramer](https://arxiv.org/abs/1707.05018) analyze frequency-dependent distributed loss, in particular idealized brick walls. The loss profile here is quadratic and finite at every finite frequency.
* The [discretized NLS upper bound](https://arxiv.org/abs/1502.06455) treats a conservative deterministic step. [High-power asymptotics](https://arxiv.org/abs/1610.06458) and the [continuous-space split-step lower bound](https://arxiv.org/abs/2011.11341) address limiting regimes. We first take the duration limit at fixed finite power and fixed physical coefficients.
* The [small-Kerr analysis](https://arxiv.org/abs/2106.11586), [shaped input lower bounds](https://arxiv.org/abs/2112.03796) and [low-noise scattering analysis](https://arxiv.org/abs/2502.17702) address other regimes or signaling choices. See also the [optical communications roadmap](https://pure.tue.nl/ws/portalfiles/portal/345464159/Agrell_2024_J._Opt._26_093001.pdf) for context.

These comparisons use the public abstracts or relevant passages. Only Chen's proof strategy enters the derivation from those comparisons. The argument also uses standard Fourier analysis, Itô calculus, stationary spectral representation, the pointwise ergodic theorem and Shannon information inequalities. No claim of absolute priority or independent confirmation is made.

