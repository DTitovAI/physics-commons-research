# PC-9262 · Exact interval bounds for the passive-scalar fourth moment and conditional stopped zero modes

**Partial result.** For a smooth stationary incompressible carrier at fixed regularization, positive diffusivity and independent white-in-time Gaussian scalar forcing, this gives an exact decomposition of the conditional variance and bounds on the fourth moment. The carrier can have memory. Calculating the turbulent exponent from independently available carrier statistics remains open.

Let $I$ be the scalar increment variance conditional on the carrier and the sampled dipole. Split it as $I=\sum_{i=0}^N I_i$ over successive exit intervals, retaining the final interval even on nonexit. Put $A_i=\mathbb E[I_i^2]$. Positivity and Cauchy–Schwarz give
$$
3\sum_i A_i \le S_4=3\mathbb E[I^2]\le 3\left(\sum_i\sqrt{A_i}\right)^2\le 3(N+1)\sum_i A_i.
$$
For $N=0$ this is exactly $S_4=3\mathbb E[I^2]$. Equations (3)–(4) bound the moment and compare logarithmic slopes from a fixed reference. The $A_i$ are pieces of the same second moment of integrated variance and may be as hard to evaluate as $S_4$.

**Conditional statements.** Both the stopped zero-mode result and $A_i=\mathbb E_{\rm init}K_i g_i$ assume the strong Markov property at the exit times for the enlarged state consisting of the normalized signed tracer distribution and a sufficient reversed carrier state or history. On this assumption the stopped harmonic extension weighted by the fourth power of the residual mass is a martingale, and the same weight transports the squared interval cost. Keeping history alone does not establish the hypothesis. The direct moment bounds require no restart property.

For $0<x=r/L<1$ and positive moments the fixed-reference slope gap is at most $\log(N+1)/|\log x|$. This estimates the loss in the bracket only. No cheaper evaluation of the interval costs, verification of the terminal survival, residence and visibility conditions for a turbulent carrier, or independent prediction of its exponent is supplied.

## Reading and verification

[Proof](proof.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with NumPy (tested with Python 3.12.14 and NumPy 2.3.5).

    python3 -I -B check.py

A short-time shear calculation gives a 17/32 fourth-moment ratio when the carrier sign is resampled halfway. Two forced flow truncations check duality, direct covariance propagation, actual first crossings and mass-weighted restarts. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9262) · [Measured inverse-cascade statistics](https://arxiv.org/abs/2504.11616) · [Shell model](https://arxiv.org/abs/2402.04198) · [Perturbative multipliers](https://arxiv.org/abs/2605.26359) · [Lagrangian simulations](https://arxiv.org/abs/cond-mat/9803190) · [Shape dynamics](https://arxiv.org/abs/nlin/0001067)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The unchanged technical selection documents the original version. The present proof and scope correction in the log supersede the earlier descriptions. The selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
