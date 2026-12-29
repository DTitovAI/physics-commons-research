# Absolute PPT and a uniform purity guarantee

Denis Titov · Independent researcher · 29 December 2026 UTC

[Proof](proof.md) · [Exact scalar certificate](certify.py) · [Separate arithmetic check](crosscheck.py)

For every finite complex bipartite system with $m,n\ge 2$, absolute PPT implies absolute separability in the range
$$
 \operatorname{Tr}\rho^2\le 1/(mn-50/49).
$$
The hypothesis of absolute PPT matters. The proof uses the off-diagonal block of a two-copy anticommutator associated with one eigenvector. This yields a stability estimate with distance at most $5d/2$ at deficit $d\le 1/50$ for normalized block-positive matrices. Sections 3 and 5 contain the main steps to check.

## What changes

* [Yongxian Zhang, Theorem 1](https://github.com/mxym/math/blob/7a8faab49bf89b25d6fddb206073fb2719396c99/research/appt-purity-finite-dimensions/uniform-purity.md) gives the sufficient constant $1.01$ in the same normalization. See also the [archived work](https://doi.org/10.5281/zenodo.25655346). The change is from $1.01$ to $50/49$. His separate fixed-orientation estimate permits a smaller product lower bound at the old radius. Our ordinary PPT corollary uses a product lower bound of $0.30$ in the scaling of §1.
* The proof gives the dependencies explicitly, including Zhang's cubic and local estimates, the exterior-square bounds in [Peng](https://doi.org/10.5281/zenodo.25440494) and [Yu](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md). The separable ball is due to [Gurvits and Barnum](https://arxiv.org/abs/quant-ph/0204159).
* My earlier [#14110](https://github.com/OpenRSI-Foundation/physics-commons/issues/14110) concerns a rank-three deficit spectrum. Its [two-copy note](https://github.com/DTitovAI/physics-commons-research/blob/837b13b45d9a285ee8e652e26c7c39a4ccbdfbbf/pc-270-orthogonal-products/defects.md) helped motivate the present test. Here the spectrum is unrestricted except for APPT and the purity bound. The earlier special-family threshold is outside this claim.
* In §7 a hypothetical strict detector at squared radius $26/25$ must have $25/26<\operatorname{Tr} W^2<49/50$ when normalized to trace one. Existence in this window is unresolved. For an explicit spectrum beyond the present guarantee see §1.

## Minimal replay

Run the following commands in this directory. The first two use only the standard library. The last uses NumPy and supplies diagnostic tests.

```sh
python3 -B certify.py
python3 -B crosscheck.py
python3 -B matrices.py
```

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
