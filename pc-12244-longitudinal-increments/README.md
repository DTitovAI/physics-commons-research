# PC-12244 · A reference-velocity test for Eulerian Lyapunov growth from longitudinal increments

**Partial result.** For common prescribed forcing, dimensionless growth at least g > 0 requires that the time-averaged squared spatial maximum of the ball rms longitudinal increment, at radius eta sqrt(24/(5g)), be at least (14g/25) times the squared Kolmogorov velocity. A second exclusion test uses a scalar resolvent of the local power. With the stated uniform envelope of exponent s and bounded nondegenerate dimensionless dissipation, the positive rate is at most of order Re_lambda^((1-3s)/(1+s)).

Recover a smoothed strain and the leftover velocity from the even and odd angular tests of the same longitudinal increment. Orthogonality combines their squares before viscosity is subtracted. A scalar resolvent and a completed square give the second test.

The envelope is an explicit extra assumption at the tested scales. There is no lower growth theorem or fitted exponent. Crossing one in turbulence and the actual large-Reynolds law remain open.

## Reading and verification

[Proof](proof.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with the standard library.

    python3 -I -B check.py

Exact rational checks cover 80 local shear polynomials, the constants and 2,000 choices of target and gradient parameters. A periodic example checks nonzero production and the increment power at four radii. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12244) · [Fixed proof of 4012](https://github.com/xiaohuang-6/pc-12244-eulerian-growth/blob/d970a98e3323fe63cf4f094829fcd50b4101dae8/proof.md) · [Review](https://arxiv.org/abs/2406.09885) · [Scaling study](https://arxiv.org/abs/2507.19972) · [DNS](https://arxiv.org/abs/1707.05864) · [Generalized exponents](https://arxiv.org/abs/2104.01235)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The technical selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
