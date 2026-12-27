# PC-11577 · Triangular zero packing fails at β = 128 and for all sufficiently large powers

Denis Titov · Proposed full solution · For expert assessment

At β = 128 the polynomial liminf is below 0.898, while the optimized triangular discrepancy exceeds 0.930. Two integer certificates verify the separation using a cell of shape τ = 1/2 + 3i/2 against the triangular cell. Independently, as β tends to infinity the best captured fraction (one minus optimized discrepancy) over lattices with one simple zero per cell is asymptotic to √(4π/(β log β)), versus 8/β for the triangular shape.

The counterexample refutes the proposed general equality. The large-power optimum is for periodic weighted moduli with one simple zero per primitive cell. We leave open the first failure exponent, the classification for other β and the sharp unrestricted optimum. The argument leaves β = 1, 2 untouched.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

The first program groups Fourier coefficients by residue. The second uses 32 equally spaced heights and bounds the relative aliasing by 1/1000. Their respective exponential enclosures use a Taylor series and rational binomial bounds. Both use the weighted theta series. These are internal checks. Sections 4 and 5 give a separate analytic argument.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011577/) · [Hedenmalm, §7.1](https://arxiv.org/abs/1602.03358) · [Wennman](https://arxiv.org/abs/1605.08674) · [Bergweiler and Eremenko, §1](https://arxiv.org/abs/1507.01704) · [Di Fratta and Slastikov, §8](https://arxiv.org/abs/2611.17543)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Local environment identifiers are omitted. One local path is marked as removed in the failed test record. This record does not represent a complete session export.
