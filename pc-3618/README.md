# PC-3618 · An in-band lower bound on total Maxwell scattering for a fixed coupled material inventory

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3618) · [Proof](proof.md) · Proposed partial result

For a fixed incident plane wave, a finite band $[a,b]$ with $a>0$ and a bounded design region, I derive a layout-independent positive lower bound on the worst-case total scattering cross section, allowing absorption. For each layout the bound holds on a subset carrying at least $1-2/\pi$ of the band's Poisson measure at the test frequency. The formula uses the enclosing radius, occupied volume bound and two imaginary-frequency material bounds, with explicit dependence on bandwidth and electrical size.

I assume a local analytic susceptibility $C$ with $\operatorname{Im}(zC)\succeq0$ and at one imaginary frequency $0\preceq C(i\xi)\preceq MI$ with a strictly positive integrated coupling to the incident six-vector. Ordinary isotropic dielectric inventories are an example. Volume alone can fail for a polarization-blind anisotropic response. The proof removes the incident phase, proves passivity for the resulting volume response and controls the error of angular polynomial reproduction on a positive-measure frequency set. The bound is conservative and no optimality is claimed. Our earlier [PC-3615 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/330) treats an all-frequency trace identity and upper bounds. The present result is a lower bound on scattering itself over a prescribed band. The code checks the constants and auxiliary identities, with the operator argument left for mathematical review.

## Reproduction

Run **python3 -I verify.py** from this directory with assertions enabled. The main calculation uses only the standard library and was tested with Python 3.12.14. The program checks the spherical polynomial identities, degree choices, example bounds, Mie dipole normalization and free Maxwell symbol. It does not simulate all arrangements or verify the analytic proof. See [output](verification.txt), [research log](log.md) and [replay](trace/README.md). The catalogue specifies expert review and provides no official checking program.

## Sources consulted

- [Miller and Monticone, OQ16](https://arxiv.org/abs/2605.24738), [Hashemi et al.](https://arxiv.org/abs/1203.2190), [Strekha et al.](https://arxiv.org/abs/2408.00710) and [Gustafsson on the forward sum rule](https://portal.research.lu.se/en/publications/time-domain-approach-to-the-forward-scattering-sum-rule-2/).
- [Cassier and Milton](https://arxiv.org/abs/1610.08592) and [Cassier, Milton and Welters](https://arxiv.org/abs/2601.02169) on Herglotz and quasistatic bounds.
- [Welters et al.](https://arxiv.org/abs/1405.0238), [Cassier et al.](https://arxiv.org/abs/1512.05838) and [Zhang et al.](https://arxiv.org/abs/2211.04457) on passive electromagnetic response.
- [Mie coefficients](https://miepython.readthedocs.io/en/stable/07_algorithm.html) and [cross-section normalization](https://usask-arg.github.io/scatrs/theory/mie.html) for the sphere comparison.

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, proof development, drafting and verification. Python standard library for rational inequalities, polynomial reproduction and Maxwell symbol tests.
