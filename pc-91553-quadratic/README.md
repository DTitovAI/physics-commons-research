# Balanced Dyck adsorption for quadratic periods and two exceptional gaps

Denis Titov · DTitovAI · partial result · [PC-91553 · Balanced spacing of attractive sites in a Dyck polymer](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91553)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

The floor set uniquely maximizes the critical increment up to translation for $T\ge C k^2$ with an absolute constant. It also maximizes it for $T=qk\pm2$ for $k>2$ and sufficiently large integer $q$, uniformly in $k$. For $T=qk-h$ with $1\le h<k$ and $q\ge C h^6$, we also prove optimality if $h=3$ or $h$ divides $k$. At every density, two maximizers differing by two replacements must have alternating unmatched sites.

The new steps are a perturbation estimate in the maximum gap error, a first crossing at half the largest error, a loop-erased walk comparison for pairs in an arbitrary subcritical background, and transfer norm interpolation for defects. The constants are existential. General comparable densities remain open and no uniqueness is claimed for the new exceptional-gap families outside the quadratic regime.

## Prior work

[#15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) gives the marked-contact reduction. [#15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807) gives the central transfer Hessian. [#15927](https://github.com/OpenRSI-Foundation/physics-commons/issues/15927) treats $T\ge C k^{13/2}$. Our [#16050](https://github.com/OpenRSI-Foundation/physics-commons/issues/16050) treats $T\ge C k^{5/2}\sqrt{\log(2k)}$ and $T=qk\pm1$ for large $q$. This submission improves the first bound and goes beyond one exceptional gap.

[#15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) · [Zhang and Cui](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md) · [Soga](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/proof.md) · [Kuang](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91553/README.md) · [our previous proof](https://github.com/DTitovAI/physics-commons-research/blob/a02607e7466ab9ae3e1c6292c39dfa33cb4d26e9/pc-91553/proof.md) · [Fomin](https://arxiv.org/abs/math/0004083)

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer. Compare the [output](check.txt). The [program](check.py) uses no network access. Exact checks cover cyclic transfer determinants, planar inequalities in finite-height cylinders, integer spacings and trace comparisons. The direct Catalan tests through period 13 use floating point. These diagnostics are separate from the proof. The problem is marked for expert verification. There is no official automated checker.
