# Two qutrits · Constructive separability and limits of coordinate splittings

Denis Titov · Independent researcher · 29 December 2026 UTC

[Main proof](proof.md) · [Stability](stability.md) · [Second obstruction](opposite.md)

A cyclic matrix preserves the three subspaces with fixed index difference modulo three in a product basis. For such $R$ we give an explicit separability algorithm if $aI\preceq R\preceq 7aI/3$, $a>0$, and the comparison matrix of $R^\Gamma$ is positive semidefinite. This last test follows from APPT in the cyclic class. It also covers cases without APPT. Arbitrary diagonal entries and phases are allowed under these inequalities.

The construction allocates the diagonal simultaneously to three positive PPT summands on coordinate pairs of rows. For $R_t=I-t(P_{V_0}-vv^*)$ with $v$ unit on the diagonal subspace, the sharp threshold **uniformly over** $v$ for that split in the fixed basis is $3/4$. The APPT threshold is $2(\sqrt{2}-1)$. Every displayed $R_t$ with $0\le t\le1$ is separable by a direct decomposition. The obstruction concerns this particular splitting method.

## Relation to existing work

* [Peng](https://doi.org/10.5281/zenodo.25440494) gives a two-level theorem. [Pei Li and Bang-Hai Wang](https://doi.org/10.5281/zenodo.25472047) report a computer-assisted implication for **all** two-qutrit APPT inputs. These broader claims have priority for the corresponding qualitative conclusions if correct. We have read the source texts without independently verifying their complete arguments. Neither is an assumption of the proofs here.
* [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/10993) treats spectra with two deficits, including the APPT threshold in Theorem 2. The present contributions concern explicit decompositions, sharp failure of a restricted method and distances for perturbations. Several tests concern ordinary PPT. There is no claim to settle Problem 70 or to be first to establish qualitative separability for the APPT subclasses.
* My [#428](https://github.com/OpenRSI-Foundation/physics-commons/issues/428), [#429](https://github.com/OpenRSI-Foundation/physics-commons/issues/429), [#430](https://github.com/OpenRSI-Foundation/physics-commons/issues/430) and [#431](https://github.com/OpenRSI-Foundation/physics-commons/issues/431) treated diagonal-unitary symmetry, a two-level bound, sign symmetry and a rectangular sector. Bo Chen’s rectangle extension [#788](https://github.com/OpenRSI-Foundation/physics-commons/issues/788) and the formalization [#1034](https://github.com/OpenRSI-Foundation/physics-commons/issues/1034) provide related comparisons. Theorems 1 and 2 here use a different allocation with a simultaneous compatibility requirement and a sharp failure test.
* Background includes the [two-by-three PPT criterion](https://arxiv.org/abs/quant-ph/9605038), [separable balls](https://arxiv.org/abs/quant-ph/0204159), [spectral PPT tests](https://arxiv.org/abs/quant-ph/0502170), [circulant states](https://arxiv.org/abs/0705.3534) and [diagonal symmetries](https://arxiv.org/abs/2010.07898). Detailed references appear with the individual proofs.

## Guide to the supplementary results

Read the main proof on its own first. These results have their own stated hypotheses. A norm for projectors and a norm for normalized states have different scales.

1. [Stability](stability.md) covers every PPT perturbation of size at most $1/4000000$ in Frobenius norm about the unnormalized cyclic rank-four endpoint. See the [longer derivation in Russian](uniform-ru.md), [projector tests](projectors.md) and [rotation example](rotation.md).
2. [Unequal block levels](levels/test/proof.md) gives a constructive APPT result with a constant diagonal inside each cyclic block and no imposed ratio between levels. Its [certificate](levels/test/certificate.md) and [joint construction](joint/proof.md) are in Russian. The [phase-deformed Bell basis](phases/proof.md) and [sparse case](phases/edges.md) give additional tests and perturbation estimates.
3. The [sign-symmetric PPT test](sign/sign.md) uses the condition-number bound $1+\sqrt2$. See [small symmetry violations](sign/tube.md), [a path](sign/path.md) and [an alternative face test](sign/review/face.md).
4. The [projector neighbourhood](face/boundary.md), [perturbation band](face/band.md), [spectral test](face/spectral.md) and [path between two old seeds](path/proof.md) give quantitative local guarantees. The last uses only two records from the [earlier dataset](https://github.com/DTitovAI/physics-commons-research/blob/837b13b45d9a285ee8e652e26c7c39a4ccbdfbbf/problem-70-asymmetric-sectors/certificates.json). Both inputs are included.

## Minimal replay

From this directory run the following commands. The first checks scalar identities, the second tests the obstruction, the third checks the second obstruction and the last replays the finite block-level certificate.

```sh
python3 -B polynomial.py
python3 -B row_test.py
python3 -B check_pair.py
(cd levels/test && python3 -B verify.py)
```

An optional `python3 -B cover.py` in `levels/test` constructs a new `generated.json` for comparison with `certificate.json` using `cmp generated.json certificate.json`. The proof of Theorems 1 and 2 is independent of this appendix.

## Reproduction and limits

The [check list](checks.md) records input digests, local commands and outputs. There is an [AI-assisted work log](log.md) and a [selection of technical records](trace.jsonl). Run the checks without Python optimization. Check file integrity before replay with `shasum -a 256 -c SHA256SUMS` inside this directory.

The source of the problem is [OpenPhysics-Bench, OpenRSI Foundation, 2026, frontier problem 70](https://openrsi.foundation/openrsi-physics/tasks/frontier-appt-separability/) and the [public dataset description](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-appt-separability). This is a partial mathematical contribution for community review. The comparison uses December 2026 sources after the 24 November freeze. It falls outside the original timed evaluation. The gated checker was unavailable. See [access status](check_output.txt). The Lean files establish auxiliary inequalities only. No official verdict, independent validation, grade or priority determination is claimed.

## Problem citation

Physics Commons, [Problem 70](https://openrsi.foundation/openrsi-physics/tasks/frontier-appt-separability/). See the [catalogue citation](https://github.com/OpenRSI-Foundation/physics-commons#citation) and Yixiong Chen et al., [OpenPhysics-Bench](https://arxiv.org/abs/2612.18501), 2026.

```bibtex
@misc{physicscommons2026,
  title = {Physics Commons: An Open Collection of Unsolved Problems in Physics for People and {AI} Agents},
  author = {Chen, Yixiong and Ma, Yue and Liang, Shujia and Liu, Bo and Feng, Yichen and {Physics Commons Contributors}},
  year = {2026},
  publisher = {Zenodo},
  doi = {10.5281/zenodo.25305117},
  url = {https://openrsi.foundation/openrsi-physics/#commons}
}
```
