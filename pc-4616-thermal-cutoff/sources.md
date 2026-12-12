# Scope and related work

Denis Titov · PC‑4616 · 12 December 2026

## The question and the model

[Physics Commons PC‑4616](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4616) asks about a random weak Euler limit from **one fixed deterministic** initially rough field. [Eyink and Goldenfeld](https://arxiv.org/abs/2512.24469) discuss spontaneous stochasticity. [Mailybaev and Moriconi](https://arxiv.org/abs/2602.24221) discuss the renormalization-group perspective. Related physical and numerical work includes [thermal fluctuations near the dissipation range](https://arxiv.org/abs/2107.13954), [Bandak et al.](https://arxiv.org/abs/2401.13881) and [Gosteva, Brachet and Canet](https://arxiv.org/abs/2507.05811). Evidence for large-scale randomness is distinct from a proof of nondegeneracy in the joint limit.

Here viscosity and fluctuation act on the **same finite Fourier subspace**, including all its nonzero transverse modes. The cutoff grows as a power of the Reynolds number. Conclusions for a stress filter with no corresponding velocity projection, a smoothed noise spectrum with arbitrarily weak high-mode diffusion, a different temperature law or a nonperiodic boundary require additional arguments. [Gess, Heydecker and Wu](https://arxiv.org/abs/2311.02223) consider a large-deviation regime for the stochastic equations. We do not use that result to take the present limit.

## Relation to the conditional Euler limit

[Eyink and Peng](https://arxiv.org/pdf/2409.13103) give a conditional statistical Euler limit using uniform spatial regularity. Their discussion of thermal scaling around equation (22) motivates the exponent balance. We do not claim priority for the dimensional balance between mode count and temperature. What is submitted here is a derivation of a lower increment bound for the actual nonlinear laws from deterministic data, an energy-work estimate, and the separation of a high-frequency thermal band in quadratic tests. The compactness criteria ask for a vanishing compensated second moment in the indicated order of limits. They assume no fixed positive power law. They do not prove that any given turbulent sequence satisfies that test.

Remark 3 of the same paper discusses **local** energy dissipation in limiting solutions. The inequalities here are integrated in space. A nonnegative loss integrated over the whole box cannot exclude negative contributions on individual spatial subsets.

## Mathematical tools and earlier submissions

The Fourier split behind the Nash inequality, the maximum principle, Gaussian entropy dissipation and the Gaussian logarithmic Sobolev inequality of Gross are classical. For the latter see also [Fathi, §3](https://arxiv.org/pdf/1812.02703). Parts I, V and VI include the constants or short derivations needed for the growing dimensions. The work-weighted evolution exploits the phase-volume and energy conservation of the Euler drift. Part VI uses different Gaussian reference variances on the two bands.

[My earlier PC‑714 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/647) supplies the scale-dependent smooth comparison and weak quadratic stress strategy used in [Part IV](variance.md). [PC‑4615](https://github.com/OpenRSI-Foundation/physics-commons/issues/650) and [PC‑2429](https://github.com/OpenRSI-Foundation/physics-commons/issues/655) motivated testing a single longitudinal component. Here the second-order spherical multiplier is derived directly by Parseval. [PC‑3128](https://github.com/OpenRSI-Foundation/physics-commons/issues/648) studies randomness of particle positions. It would not establish randomness of the velocity from a fixed start, which is the issue here.

The comparison with these sources does not establish priority or supply external validation of the new arguments.
