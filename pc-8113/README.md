# PC-8113 · Strong unfiltered Vlasov–Maxwell–BLTP limit with local initial data and a sharp quadratic error

Denis Titov · Proposed full solution · For expert assessment

Choose D(0) = E(0) equal to the Maxwell initial electric field, the same B(0), and ∂ₜE(0) = curl B(0) − j(0) in units c = 1. The vacuum law forces the magnetic auxiliary datum H(0) = B(0) + ℓ² curl j(0). I prove existence on a common positive interval and strong O(ℓ²) convergence of the densities and both field pairs in each fixed Sobolev order, including convergence of the Lorentz force. The bound extends over compact intervals of smooth Maxwell evolution with controlled supports and norms. The proof uses the exact Maxwell and massive split with the same evolving current. The rate for these data is attained on a charged example at time πℓ.

This is the continuum limit for smooth preparations. The point-particle derivation, rough-data limit and global regularity question are outside the claim. The comparison with Cheverry and Ibrahim uses the publisher abstract and the catalogue summary of §4.2. I could not retrieve their full paper and use no lemma from it.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

The first check compares the original and split evolutions by exact rational time derivatives through order 18 on 30 longitudinal, transverse and zero-frequency test cases. The second checks the fast half-period and a resonant control on a scalar oscillator. These tests complement the analytic proof.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-008113/) · [Elskens and Kiessling, §5.1](https://arxiv.org/abs/1910.11951) · [Kiessling, after (47)](https://link.springer.com/content/pdf/10.1007/s10714-026-03590-7.pdf) · [Cheverry and Ibrahim, abstract](https://www.tandfonline.com/doi/abs/10.1080/03605302.2025.2486764)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Local environment identifiers are omitted. This record does not represent a complete session export.
