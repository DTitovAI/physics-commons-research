# Technical work log · 26 December 2026 UTC

- Read [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11815) and [Grassl et al.](https://arxiv.org/abs/1611.08962), including the zero-index convention in Lemma 2. Compared related material on finite cyclic roots, including [Haagerup](https://arxiv.org/abs/0803.2629). No finiteness theorem for cyclic roots is needed.
- Converted the shared unbiasedness conditions to a pair of flat Fourier products. A preliminary version considered varying the interpolation scale and detecting the first nonconstant degree. At the symmetric scale the two complementary order bounds alone force integrality.
- Tested whether the quadratic-character multiplier can alter intermediate coefficients. Its character part disappears with this scaling, while the exceptional entry contributes the highest degree. The two Fourier shifts then force a constant root in every required characteristic.
- Checked the neighboring [submission #3427](https://github.com/OpenRSI-Foundation/physics-commons/issues/3427) during the comparison. Its §1.1 already contains the scaled interpolation step. Added explicit credit in the proof. Its main statements are in composite dimensions.
- Ran **python3 -I -B check.py**. The test uses direct finite-grid binomial expansion in both Fourier conventions, cyclic convolution for the Gauss sign, a discriminant check and the compatible example at 3. See [the output](checks.txt) and [internal audit](review.md).

The technical excerpts in trace.jsonl are selected records of searches, public downloads, calculations, drafts and tests. Their event times are UTC. Draft observations can be superseded by later checks. The current proof is proof.md.
