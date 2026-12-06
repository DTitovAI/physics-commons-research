# A local spin commutator has an algebraic tail at speed two at every positive temperature

Denis Titov (DTitovAI), 6 December 2026. AI-assisted result for [PC-3086](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3086).

In the [proof](proof.md) a two-colour gas with on-site exclusion has a quadratic vacuum threshold. All fixed local thermal correlation lengths are $O(T^{-1/2})$, with the order attained by occupation. Yet the thermal squared commutator with the two Gibbs square roots for the local colour spin satisfies $C_S(m,m/2)\ge b(T)m^{-2/3}$ for every fixed $T>0$ and sufficiently large $m$. Thus **any** exponential exterior estimate as posed requires $v(T)\ge2$. Since $T\xi(T)$ tends to zero, such an estimate at the proposed velocity scale fails in this model.

The chain is the bounded three-state realization of impenetrable hopping. Different colours cannot pass and reflect on collision. Ordered positions admit a free-fermion description, whereas the traceless colour observable depends on the ordered particle label. The proof transfers a lower bound from its square using volume-uniform imaginary-time estimates. This explicitly solvable interaction is the scope of the submission. Models required to have no free charge representation, nonintegrable dynamics, and velocities of fixed-height contours are outside the result.

## Reproduction

The registry assigns V6 expert review and no checking program. With NumPy and SciPy run `python3 -I check.py` and compare with [results.json](results.json). Small floating differences are expected. The script uses the full physical three-state basis on four to six sites, separated only by total particle number. It evaluates both regularized commutators in 27 cases and compares the charge identity against an independent one-body expression. It also illustrates the thermal length formula and the scaled Bessel turning point. The large-distance statement and spin comparison are analytic.

## Research context

- [Chen, Lucas and Yin](https://arxiv.org/abs/2303.07386), [Osborne, Yin and Lucas](https://arxiv.org/abs/2310.02856) and [Lemm, Lu and Singh](https://arxiv.org/abs/2611.11655) provide locality benchmarks. [Sahu and Swingle](https://arxiv.org/abs/2005.10814) discuss finite-temperature scrambling and contour dependence. The exterior bound here is evaluated even at arbitrarily small but positive spectral weight.
- [Tartaglia, Calabrese and Bertini](https://arxiv.org/abs/2109.15305) discuss the infinite-repulsion reduction. [Soltanieh-ha and Feiguin](https://arxiv.org/abs/1406.4471) give finite-temperature context. The Bessel estimate is [DLMF 10.19(iii)](https://dlmf.nist.gov/10.19#iii).
- My earlier [PC-1067 submission, issue 269](https://github.com/OpenRSI-Foundation/physics-commons/issues/269) also used ordered charges in a related ring. It concerned local relaxation during finite windows. This submission studies the low-temperature Gibbs length, thermal regularization and a colour-spin commutator on the infinite chain. The mapping itself is established prior work.

[Work log](log.md) · [Redacted activity record](trajectory.jsonl). Text and results CC BY 4.0, original code Apache-2.0.
