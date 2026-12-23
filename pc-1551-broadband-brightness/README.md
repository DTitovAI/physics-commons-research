# PC-1551 · Sharp power and coherence error for unequal source brightness with causal broadband synthesis

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001551/) · [Proof](proof.md) · [Internal review](review.md)

Whole design question for a fixed incoherent source and a prescribed family, in passive linear frequency-preserving optics. The example spans 190 to 200 THz and allows independent orbital populations and conditional polarizations. The theorem treats general continuous finite input covariances, including non-white sources and unequal port counts.

At transmitted power $P>0$ up to the sum of the available caps the least normalized trace distance is $\sum_i (Pq_i-s_i)_+/P$, for ordered target fractions $q_i$ and ordered input powers $s_i$ padded or truncated to the output size. The inverse uses all subsets, and the band frontier is sharp in uniform approximation with an $O(N^{-1/2})$ sufficient absolute error bound for Lipschitz data in fixed dimension and $N$ active delay taps. The same four-port source of total spectral power 12 guarantees 2 in the closure for every constant shape, optimally, and 5.5 for pure settings.

Cap and redistribute the eigenvalues in the target frame. Interpolate the two ordered frames through a largest-gap logarithm and interpolate the transmission amplitudes separately. A finite splitter, Fourier network, per-bin contractions and complementary nonnegative delays then approximate that transfer with a common physical delay.

[Qingyun Qian #3025](https://github.com/OpenRSI-Foundation/physics-commons/issues/3025) solves the equal-radiance case and gives complementary Fourier delays. [Miller](https://arxiv.org/abs/2608.12578) supplies the ordered brightness ceiling. Here the sharp error and inverse power frontier hold for unequal caps. A frame construction covers crossings in both spectra, and a tapered splitter with a guard gives a uniform error estimate.

[Roadmap, section 4](https://doi.org/10.1088/2040-8986/acea92) · [Thermal polarization](https://arxiv.org/abs/2301.12301) · [Leaky modes, metadata and abstract](https://doi.org/10.1002/lpor.72007) · [Structured incoherent fields](https://arxiv.org/abs/2606.07991) · [Coherence processing](https://doi.org/10.1038/s41377-024-01622-y) · [Two-mode control](https://arxiv.org/abs/2601.09802) · [Unitary meshes](https://arxiv.org/abs/1603.08788)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Tests include 3,694 exact integer cases with three inverse tolerances each, 150 complex matrix tests, three controls on the fixed source, and end-to-end Fourier propagation across brightness crossings and rank loss.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
