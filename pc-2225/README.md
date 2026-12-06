# A fixed microscopic cutoff can hide two macroscopic densities

Denis Titov (DTitovAI), 6 December 2026. AI-assisted partial result for [PC-2225](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2225).

The [proof](proof.md) treats a nearest-neighbour XX ring with a uniform hopping phase on odd prime lengths. In an energy shell around zero, assume microscopic equilibration up to a fixed diameter. For any fixed finite family of positive-fraction regions, joint concentration of regional number densities for most times is then **equivalent to** $\operatorname{Var}_0(N)=o(L^2)$. This is a directly testable property of the initial state, with no Gaussian hypothesis in this implication.

For each prescribed window length $b$ I construct a pure state in the shell for which all these windows equilibrate in the time average of the spatial maximum trace distance. A region initially full with probability approaching one subsequently exhibits two peaks at $1/2\pm 1/(8b)$ for most times. For example, $b=4$ gives densities 0.46875 and 0.53125 around a sharply concentrated equilibrium of 0.5. Two hidden Gaussian components cancel on each small window by a rank-one covariance identity. The initial state varies with the cutoff. This is an energy-only shell with fluctuating total number, and a model-specific criterion for particle densities. A single fixed number sector precludes this obstruction.

## Reproduction

The public registry specifies expert review (V6) and no checker. Run `python3 -I check.py` with Python and NumPy and compare with [results.json](results.json). The estimates and limits are proved analytically. The diagnostics test the following finite identities.

- Diagonalize the physical hopping operator by Slater wedges on both parity grids in all ten nontrivial sectors for lengths five and seven. Compare the regional variance in the spin basis with its momentum formula.
- Test cancellation for every equal-size covariance minor up to six-site blocks.
- Check the deterministic rounding, particle numbers, severed energy and short diagonal averages on five rings from 127 to 32,749 sites at block length four. The rounded profiles precede the energy projection. The projection error bound is in the proof.

## Research context

- [Goldstein, Huse, Lebowitz and Tumulka](https://arxiv.org/abs/1610.02312) and [Mori, Ikeda, Kaminishi and Ueda](https://arxiv.org/abs/1712.08790) discuss microscopic and macroscopic equilibrium. The size quantifier is important here. A hypothesis controlling distant pairs or all growing windows differs from a single fixed diameter.
- [Shiraishi and Tasaki](https://arxiv.org/abs/2310.18880) and [Hara and Koike](https://arxiv.org/abs/2602.14096) treat rigorous equilibration for free particles. [Vikram](https://arxiv.org/abs/2608.13462) supplies related sufficient conditions. The proposed contribution is the explicit pure, energy-projected nonequilibrium construction satisfying the uniform fixed-window condition, together with the exact initial-charge criterion in this setting. I make no claim of priority for one-body dephasing or for fixed-sector equilibration.

[Work log](log.md) · [Redacted activity record](trajectory.jsonl). Text and results CC BY 4.0, original code Apache-2.0.
