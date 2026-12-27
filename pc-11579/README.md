# PC-11579 · Log-free growth of twisted Hecke zeta on every fixed half-plane, with a power saving above δ/2

Denis Titov · Proposed partial result · For expert assessment

For every fixed real σ₀ we obtain log |Z(σ+it,ϱ)| ≤ C |t|^δ uniformly for σ ≥ σ₀ at high frequency, eliminating the entire factor (log |t|)^(2−δ) in the question. Whenever σ₀ > δ/2 we improve the exponent to δ−η for some η > 0. Constants may depend on w, ϱ and σ₀.

The proof allows arbitrary fixed unitary translation phases. No matching lower bounds or uniformity as δ approaches 1/2 are claimed.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Exact interval and matrix computations test the word geometry, factor order, first crossing and exponent inequalities on selected cases. These examples cannot establish a uniform asymptotic. The proof is analytic.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011579/) · [Naud, Pohl and Soares, formula (3) and Propositions 2.1–2.2](https://arxiv.org/abs/1810.04489) · [Soares, Theorem 1.1](https://arxiv.org/abs/2005.11808) · [Qian and Yu on covers](https://github.com/QingyunQian/OpenProblemHunter/blob/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-011578-hecke-stopped-branches/README.md) · [Qian and Yu on cusped surfaces](https://github.com/QingyunQian/OpenProblemHunter/blob/479efedcd68b9f4b35a1011a1f03acf663f79a66/problems/PC-009139-cusped-fractal-window/README.md)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Local environment identifiers are omitted.  This record does not represent a complete session export.
