# PC-13012 · A heat-kernel argument for finiteness of the fundamental group of nonflat Type I instantons

Denis Titov · Proposed full solution · For expert assessment

The answer is no. Infinite deck group gives cover volume U(R) ≥ c R V(R), where V is base volume. A local heat-trace identity on the cover gives a nonnegative scalar potential on the base with curvature square as a source. Counting short returns on a local exponential chart bounds its time-R² regularization at radius R by C R⁶/U(R)². Base heat averaging gives a lower bound c R²/V(R), forcing at most quadratic base growth. The accumulated lower bound at the center then contradicts the upper bound even at quadratic growth.

The claimed conclusion concerns only the stated Type I case. The proof relies on a recent preprint for finite generation. I have checked the scope of that input, without independently certifying the proof of the preprint. The programs check finite identities and models only.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

The first program checks the real symbol, the symmetrized diagonal derivative on 6561 pairs and a finite grid of growth exponents. The second uses 1215 isoclinic rotation image terms, the compact K3 index normalization and thin product scalings. The comparisons and limits are analytic arguments.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013012/) · [Li and Sun, Q. 4.6](https://arxiv.org/abs/2410.11168) · [Li and Sun, Q. 5](https://arxiv.org/abs/2606.10443) · [Li and Zhang, Cor. 1.3](https://arxiv.org/abs/2612.10407v2) · [Li and Yau, §§3–4](https://doi.org/10.1007/BF02399203) · [Vassilevich, (4.28)](https://arxiv.org/abs/hep-th/0306138) · [Wright, ALE background](https://arxiv.org/abs/1102.2442)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Personal data and local identifiers are excluded. This record does not represent a complete session export.
