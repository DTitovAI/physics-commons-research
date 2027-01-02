# PC-91730 · A uniform finite Steklov prefix distinguishes isosceles from scalene triangles

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Proposed full solution to the existence question. The proof treats compact subsets of nondegenerate shapes, flat shapes near the symmetric split and narrow wedges with a vanishing short side. The dependency on full-spectrum rigidity is confined to §2.

## Reproduction

Use Python 3 with assertions enabled and run `python3 -I -B check.py` in this directory. The [reference output](check.txt) includes rational tests, Bessel limits and independent harmonic polynomial Ritz comparisons using decimal arithmetic. Tiny deviations in the final digits have no role in the argument.

## Scope and provenance

The statement is existential. No explicit global N or claim that two eigenvalues suffice throughout is made. The interior argument invokes Uyar's v2 preprint as a theorem, without independently certifying that preprint. I would especially welcome scrutiny of the common boundary residual and the uniform small-shear argument in §§5–8.

[Xiaotian Li, problem proposal #17982](https://github.com/OpenRSI-Foundation/physics-commons/issues/17982) · [Huang #19537, limiting frequencies and curvature](https://github.com/xiaohuang-6/pc-91730-steklov-triangle-n2/blob/f09d8553cd80eb404d4425bca9e8dc109307434b/proof.md) · [Uyar, v2](https://doi.org/10.5281/zenodo.25440414) · [Uyar, first theorem](https://github.com/aliuyar1234/steklov-rigidity-euclidean-triangles-lean4/blob/v2.0.0/PAPER.tex) · [Dryden et al.](https://arxiv.org/abs/2604.18977) · [Analytic curve selection, §7](https://www.numdam.org/article/PSMIR_1986___4_29_0.pdf)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
