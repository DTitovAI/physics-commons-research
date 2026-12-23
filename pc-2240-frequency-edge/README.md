# PC-2240 · An extensive-filling Liouvillian Chern line and a change from 2 to 1 at fixed no-jump Hamiltonian

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002240/) · [Proof](proof.md) · [Internal review](review.md)

Sufficient conditions for size-uniform survival of a chosen isolated sector, and a failure mechanism with nontriangular recycling. We select the simple line of maximum imaginary part of the Liouvillian over common physical twists on two-dimensional tori. The full solution claim refers to the stated choice-of-sector problem.

For gapped finite-range free fermions with sufficiently weak even number-conserving local interactions and jumps, Section 2 gives a coefficient-norm test for uniform isolation on the whole interpolation. It allows inter-copy density interactions and yields twice the occupied-band Chern number. Separately, with a neutral spin per cell and a small fixed nonzero density interaction, two strong-jump families have identical $H_{\rm eff}=H-3iL^2 I/2$. For rate imbalance $1/4$ the Chern number remains 2. For imbalance 1 it changes from 2 to 1. The frequency gap on the first path and at both endpoints of the second is at least $1/8$ uniformly in twists and size. A closing is forced somewhere on the second path. Its location at $s=1/2$ is asserted only at zero interaction.

Rotate the doubled operator by $i$ and use the complex perturbation theorem of De Roeck and Salmhofer. In the strong example a partner jump cancels a product only in opposite-spin blocks. The selected block sees opposite mass shifts on its two copies. Each wrong spin costs at least four units in the Hermitian-part comparison.

[Qian, #3023](https://github.com/OpenRSI-Foundation/physics-commons/issues/3023) treats several regimes, including scalar recycling and a bounded-excitation stability criterion with a uniform conditioning hypothesis. We supply a local test at extensive filling in the full operator space, and a pair of strong-jump paths with the same no-jump generator, noncentral action within the selected spin block and analytically distinct endpoint integers.

[Bergholtz et al.](https://arxiv.org/abs/1912.10048) · [Yoshida et al.](https://arxiv.org/abs/2005.12635) · [Chaduteau et al.](https://arxiv.org/abs/2507.07187) · [De Roeck and Salmhofer, Theorems 3 and 11](https://arxiv.org/abs/1712.00977) · [Asbóth et al.](https://arxiv.org/abs/1509.02295) · [Sticlet et al.](https://arxiv.org/abs/1201.6613) · [Wang et al.](https://arxiv.org/abs/2609.14390) · [Jiang et al.](https://arxiv.org/abs/2609.07228)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks the local cancellation and missing-partner control, builds the 64-dimensional one-cell generator directly, locates the free crossing, and finds 2, 2 and 1 for the initial and final lines on an illustrative small interacting torus.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
