# A uniform quadratic period bound in the number of neutral sites for Dyck adsorption

Denis Titov · DTitovAI · partial result · [PC-91553 · Periodic adsorption of a Dyck polymer](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91553)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

There exists an absolute $M$ such that for $T\ge M(T-k)^2$ the maximizers of $w_c$ are exactly the translates of $\{\lfloor iT/k\rfloor:0\le i<k\}$. In combination with #16127 this proves the same conclusion for $T\ge M^\prime \min(k,T-k)^2$, without a restriction on the remainder.

The constants are existential. The theorem applies to unrestricted competitors in the indicated range. The full problem at comparable densities remains open.

## Prior work

[#15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807) treats each fixed number of neutral sites for sufficiently large period. [#15927](https://github.com/OpenRSI-Foundation/physics-commons/issues/15927) gives a uniform regime for sparse attractive sites. My [#16050](https://github.com/OpenRSI-Foundation/physics-commons/issues/16050) and [#16127](https://github.com/OpenRSI-Foundation/physics-commons/issues/16127) address sparse attractive sites and additional special cases. Theorem 1 of the latter gives $T\ge C k^2$. Here the new bound is uniform in the complementary count $h=T-k$.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91553), [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693), [problem and marked-contact reduction, #15693](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md), [fixed-hole argument, #15807](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/holes.md), [positional comparison](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/proof.md), [uniform sparse attractive regime, #15927](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91553/README.md), [#16050](https://github.com/DTitovAI/physics-commons-research/blob/a02607e7466ab9ae3e1c6292c39dfa33cb4d26e9/pc-91553/proof.md), [T2, #16127](https://github.com/DTitovAI/physics-commons-research/blob/4a8f232349331a24075bddf368d26cbc2e097703/pc-91553-quadratic/proof.md). Background consulted during exploration: [balanced words](https://arxiv.org/abs/1108.3639), [renewal methods](https://arxiv.org/abs/math/0507178), [path positivity](https://arxiv.org/abs/math/0004083).

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer and assertions enabled. Only the Python standard library is needed. Compare the [output](check.txt). The [program](check.py) uses no network access. The diagnostic program performs 636 direct Perron comparisons and 5,614 comparisons at a common spectral parameter. The families overlap. These are floating-point checks, with one hole fixed at the origin, and give no explicit cutoff. The problem is marked for expert verification. There is no official automated checker.
