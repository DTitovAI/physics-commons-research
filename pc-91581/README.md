# Uniform Pauli collision bounds for typical high-rate stabilizers and a deterministic off-axis criterion

Denis Titov · DTitovAI · Partial result · [PC-91581 · Conditional collision of logical Pauli errors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91581)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

For each $\alpha<\log_2(168/127)$ and $r=m-k\le\alpha m$, all but an exponentially small fraction of uniform isotropic $r$-spaces satisfy the exact $2^{-k}$ bound simultaneously for all admissible iid Pauli laws. A deterministic sufficient condition is that every nonzero check has at least $4r+44$ positions outside $\{I,g\}$ for each $g=X,Y,Z$.

The exceptional stabilizers are unresolved in general. The exponent concerns their upper fraction under the stated ensemble. The collision inequality for qualifying spaces has no asymptotic slack.

## Prior work

[#15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) poses the question. [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) treats locally commuting checks. The results here allow local projections of rank two and arbitrary admissible iid noise, with a condition on the code or a small exceptional fraction of codes.

[#15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) · [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) · [Soga proof](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91581/proof.md) · [Chen et al.](https://arxiv.org/abs/2611.34474) · [trureturing](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html)

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer. Compare the [output](check.txt). The [program](check.py) uses no network access. Direct class enumeration checks the Fourier identities on all 315 rank-two spaces at length three with four noise choices each, and on six higher-rank examples. The 78-site example uses the Fourier formula and exact rational arithmetic. The problem is marked for expert verification. There is no official automated checker.
