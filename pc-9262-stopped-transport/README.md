# PC-9262 · Fourth-order passive scalar scaling from stopped signed tracer transport with carrier memory

**Partial result.** For the normalized difference of two conditional tracer distributions, the fourth power of the residual mass times a stopped harmonic extension is conserved in expectation up to an exit. The sum of the one-interval square costs transported with these weights, including the initial cost and nonexit paths, determines the fourth-order logarithmic scaling exponent whenever it exists. For N thresholds and x = separation / reference length, the error in the reference slope is at most log(N+1) / |log x|. A separate sufficient test reduces the exponent to one terminal survival law under residence and visibility bounds.

Condition on velocity history and integrate out the source. Stop the signed cloud at successive sizes, retaining the reversed carrier state. Positivity bounds the missing cross terms. The calculation uses no measured scalar multiplier transition probabilities.

These are boundary-stopped observables on an enlarged state including a conditional distribution. No homogeneous four-tracer eigenfunction, verified turbulent inertial asymptotic or numerical value of the inverse-cascade exponent is claimed.

## Reading and verification

[Proof](proof.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with NumPy (tested with Python 3.12.14 and NumPy 2.3.5).

    python3 -I -B check.py

A short-time shear calculation gives a 17/32 fourth-moment ratio when the carrier sign is resampled halfway. Two forced flow truncations check duality, direct covariance propagation, actual first crossings and mass-weighted restarts. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9262) · [Measured inverse-cascade statistics](https://arxiv.org/abs/2504.11616) · [Shell model](https://arxiv.org/abs/2402.04198) · [Perturbative multipliers](https://arxiv.org/abs/2605.26359) · [Lagrangian simulations](https://arxiv.org/abs/cond-mat/9803190) · [Shape dynamics](https://arxiv.org/abs/nlin/0001067)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The technical selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
