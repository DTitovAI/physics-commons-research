# Finite patches, width bounds and a balanced gapless network for 3D Maxwell waves

Denis Titov · Independent researcher

**Partial result for [PC-380](https://openrsi.foundation/openrsi-physics/#commons/p/PC-380).** The model is the infinite, lossless, scalar, uniformly positive bounded dielectric with constant unit permeability and vacuum speed one. I obtain an exact criterion from the full support of finite coefficient patches. It retains finer information than coordination numbers, the filling fraction or the two-point spectrum alone.

## Results

* [Patch criterion](criterion.md). At frequency $w>0$ minimize the full electric-magnetic residual on the allowed radius-$R$ patches, obtaining $b_R$. The distance $d$ to spectrum satisfies
$$
 b_R^2-2\pi^2/(3e_-R^2)\le d^2\le b_R^2
$$
where $e_->0$ bounds the permittivity from below. Thus one strictly positive lower bound certifies a gap. Fourier moment matrices supply convergent **lower** tests as well as the usual trial upper bounds. A common finite cutoff suffices with slack for compact patch families. Certified coverage of the allowed moments is an input. Relative widths follow with error control.
* [Width bound](width.md). A magnetic inverse-form inequality gives an explicit deduction from a contrast-and-filling bound using the covariance spectral measure of the dielectric. For example, at equal fractions of 1 and 9 the resulting relative-width upper bound improves from 1 to $\sqrt{32/35}$ if the centered material has no power below wave number $\sqrt{3ab}$ for gap endpoints $a,b$. The same proof gives a necessary bound on homogeneous hole sizes.
* [Structure and counterexamples](examples.md). Exact volume balance in each parking cell, connected high phase, bounded pores, isotropy, mixing and hyperuniformity can coexist with the whole positive spectrum at any prescribed binary contrast and filling. Separately a resolvent stability theorem shows how to remove hyperuniformity and stealthiness from a putative gapped seed while retaining any compact interior interval. The fixed-mean and connected variants have different guarantees.

I do not supply a three-dimensional gapped amorphous seed, a universal classification by a small list of summary descriptors, or an exact phase diagram for a uniform tetrahedral rod model. The gapless example allows arbitrarily fine layers. The stability result assumes a gap to begin with. A sharp test solely in terms of prescribed coordination and correlations for restricted networks remains open here.

## Comparison and sources

My [earlier submission #142](https://github.com/OpenRSI-Foundation/physics-commons/issues/142) and [proof](https://github.com/DTitovAI/physics-commons-research/blob/046cc818d95a4998936a6764ec22501726fc6808/pc-380/README.md) used localized plane waves to obtain a necessary filling test, a density lower bound and a thin-strut counterexample with rare dilute patches. This work gives the reverse direction with controlled error by optimizing over all pairs and treating high Fourier modes rigorously. The new counterexample fixes the filling in every cell. My [#398](https://github.com/OpenRSI-Foundation/physics-commons/issues/398) concerned periodic contrast bounds. Neither those bounds nor the [shifted-row transmission result](https://github.com/OpenRSI-Foundation/physics-commons/issues/1842) is assumed here.

[Hege, Moscolari and Teufel](https://arxiv.org/abs/2403.19055) give local patch computations with two-sided control for discrete short-range operators. The continuum weighted curl operator here has an unbounded graph and longitudinal kernel. The finite-moment relaxation in Section 3 treats these directly. The marked-cell construction uses [Gloria and Penrose](https://arxiv.org/abs/1203.1140), Proposition 2.1 and Lemma 2.4. Standard analytic background used without a separate literature check includes the spectral theorem, Plancherel, the Mihlin multiplier theorem, Sobolev embedding, interpolation and ergodic averaging.

For the geometry questions see [Liew et al.](https://arxiv.org/abs/1108.1090), [Sellers et al.](https://www.nature.com/articles/ncomms14439), [Vynck et al., Section V.1.3](https://arxiv.org/abs/2106.13892), [Siedentop et al.](https://arxiv.org/abs/2403.08404) and [Aguilar Uribe et al.](https://arxiv.org/abs/2609.00432). The review discusses conjectured roles of hyperuniformity, stealthiness and bounded holes. Finite samples and particular rod models probe narrower classes than the arbitrary patch laws used here. I request independent checks of the proof and priority.

## Reproduce

Run `python3 -B check.py` using Python 3.12 and `python3 -B stress.py` with NumPy 2.3.5. See [checks](checks.txt) and [log](log.md). For [auxiliary algebra](Width.lean) run `lake env lean Width.lean` in Lean 4.35.0 with matching Mathlib and compare [the report](lean-report.txt). The [technical record](trace.jsonl) includes earlier drafts and failed tests. See [file hashes](SHA256SUMS). These are diagnostics. The public card indicates expert review, with no official program.
