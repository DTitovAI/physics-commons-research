# PC-90644 · Compactness and equality cases for multimode pure-loss Schatten norms at real orders

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090644/) · [Proof](proof.md) · [Internal review](review.md)

The entire norm identity and amplifier dual follow from earlier preprint results, as detailed in §§1–2 and 7. The proposed advance is compactness and rigidity for the physical channels at real orders. The proof explicitly identifies which equality assertions depend on external comparisons.

For $0<\eta<1$ and $1<p<q<\infty$, every normalized maximizing sequence of arbitrary complex inputs has a strongly $S_p$-convergent subsequence after displacements. Positive optimizers are faithful with rapidly decreasing number tails, and complex optimizers are positive up to phase. With the strict comparisons of Yu, the optimizers are exactly displaced thermal products up to phase and normalization, and unit near-maximizers approach that orbit in distance.

Use signed thermal approximations to detect concentration, separate Kraus labels to control coherences, and bootstrap the two maximizing equations. This justifies the strict ladder comparison on each actual optimizer. Compactness, rapid decay and the phase conclusion in §§2–5 are independent of the sharp-value and structural comparisons. The transfer to the thermal orbit is qualitative.

[Proposal #5030](https://github.com/OpenRSI-Foundation/physics-commons/issues/5030) by Liang Yan. No previous Commons solution for this number was identified. [#2788](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788) concerns a different entropy constraint. The sharp norm is already claimed by [Yu](https://doi.org/10.5281/zenodo.25518483) and follows from [Li, Theorem 1](https://arxiv.org/abs/2612.28990). [Yu, Theorem B](https://doi.org/10.5281/zenodo.25509995) already classifies equality on the integer grid of conjugate input and output orders. No priority is claimed for those results.

[De Palma et al.](https://arxiv.org/abs/1803.02360) · [Yu F/F*/H](https://doi.org/10.5281/zenodo.25165555) · [Yu M](https://doi.org/10.5281/zenodo.25165560) · [Yu P v8](https://doi.org/10.5281/zenodo.25518483) · [Yu, integer grid](https://doi.org/10.5281/zenodo.25509995) · [Li](https://arxiv.org/abs/2612.28990)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Rational checks cover 432 pairs of ladder identities, four trace dualities, 2,744 two-mode label pairs, thermal matching, coherences and a unit-transmission negative control.

The small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
