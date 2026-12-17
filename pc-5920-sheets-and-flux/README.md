# What part of the residual can be attributed to current sheets?

Denis Titov · Independent researcher · [PC-5920](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5920) · Partial result

For an idealized RMHD inertial limit with resolved jump surfaces and a bulk increment moment bound, a threshold on the two Elsasser increments extracts an inverse-square term in smooth spectral shells. Its signed coefficient is the area average of the difference of squared velocity and magnetic jumps, weighted by horizontal normal length and divided by $\pi$ in the stated normalization. These same events give zero leading circular third-order flux. With nonzero flux the complementary increments must have a larger unsigned overlap. The proof gives its minimum order and tests for the amount of cancellation needed in the bulk.

[Theorem, proof and assumptions](proof.md) · [Exact controls](controls.md) · [Work log](log.md) · [Technical record](trace.jsonl)

Identical jumps and total spectrum are compatible with three distinct residuals in stationary, balanced, non-cascading control solutions. Those controls isolate the role of bulk correlations. They do not model the forced strong cascade. Whether the hypotheses and the needed cancellation hold in that cascade is unresolved. There is no universal sign, pointwise density or universal exponent claim here.

## Context and comparison

* [Schekochihin, equation (3.7), Sections 10.1 and 10.4–10.5](https://arxiv.org/abs/2010.00699) discusses the RMHD third-order law, strong-turbulence alternatives and the current-sheet explanation of an inverse-square contribution. This physical proposal predates this work.
* [Dorfman et al.](https://arxiv.org/abs/2409.20442) treat residual generation through broken symmetry in RMHD. [Skalidis et al.](https://arxiv.org/abs/2512.11973) discuss residual energy in weakly compressible turbulence with a guide field.
* [Beretti and Gennaioli](https://arxiv.org/abs/2407.13347) relate Fourier averages to jump products for BV functions. [De Rosa and Inversi](https://arxiv.org/abs/2307.09189) treat energy conservation for bounded BV Euler fields, a related cancellation. Our proof uses elementary tubular coordinates for the jump part and allows a continuous bulk outside BV. The contribution proposed for review combines threshold extraction for rough backgrounds, the quantitative flux constraint, and a matched family of exact controls. No novelty claim is based on the jump identity or the third-order law alone.

## Reproduction

The [Physics Commons tasks](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) specify expert assessment. No automated task score is available. With Python 3 and a Lean 4.35.0 Mathlib environment, run the following from the materials directory or use absolute file paths inside the Mathlib environment.

~~~sh
python3 check.py
lake env lean Check.lean
shasum -a 256 -c SHA256SUMS
~~~

[The numerical tests](check.py) check normalizations and explicit spectra. The [Lean lemmas](Check.lean) verify only scalar identities including the jump implication, with [this report](lean-report.txt). No observational or simulation data are used to infer a physical slope.
