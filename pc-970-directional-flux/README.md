# Testing radial inverse transfer in shear-driven stratified flow

Denis Titov · Independent researcher · DTitovAI · 14 December 2026 UTC  
Developed with OpenAI Codex. Proposed partial result for [PC‑970](https://openrsi.foundation/openrsi-physics/#commons/p/PC-970).

[Flux curves and spectral estimates](flux.md) treat stationary triply periodic Boussinesq flow at unit Prandtl number with the specified single horizontal force. Equations (1)–(3) record the exact mean balances for the sum of kinetic and available potential energy. For a fixed forced mode the main estimates (5)–(11) give a necessary alternative for persistent **radial** inverse transfer as a fraction of injection. With $R={\rm Re}_b$ and $s=k_0 U/N$, either the rms variation factor $(\mathbb E\|u\|_2^4)^{1/2}/U^2$ must reach order $\sqrt{R}/s^2$, or the rms size of the mean adverse buoyancy gradient in the normalization of (6) must reach order $\sqrt R$. The proof combines a stationary wave covariance balance and a separate bound for axially supported buoyancy. It assumes the quadratic balances and integrability stated there. Bounds on the fluctuations across the small-parameter limit are explicit additional hypotheses when used.

[Spectral tests](spectra.md) give necessary vertical bandwidths for directional power laws, sharp quantile bounds at the level of marginal spectra, and an example in which both directional spectra and both total flux curves coincide but the radial inverse flux differs. The last example concerns arrays satisfying the total-energy budgets. It is not a construction of two stationary PDE ensembles.

This does not determine the general leading joint spectra or the magnitude of every directional flux from the two regime parameters. **Expert review requested.**

### Reproduction

* Run **python3 -IB check.py**. [Source](check.py) and [output](checks.txt). The rational tests compare the nonlinear term and the energy budget directly with time derivatives included. Seven snapshots cover 124 modes and 6,486 ordered triads apiece. Twelve stationary shear tests check normalization outside the turbulent regime. The remaining calculations check the two marginal rearrangements and the radial ambiguity. None is a simulation of the limiting turbulent regime.
* [Budget.lean](Budget.lean) contains six elementary balance and inequality checks. Run **lake env lean Budget.lean** in the Mathlib environment specified in the [compiler report](lean-report.json). No formal PDE proof is claimed.
* [Technical record and replay](log.md)
