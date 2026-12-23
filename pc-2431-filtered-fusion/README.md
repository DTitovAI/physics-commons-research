# PC-2431 · Measuring a Kraichnan fusion coefficient at separated shapes and a nonlinear fifth-order flux estimate

**Partial result.** For a normalized scalar fourth moment, three separated pair configurations recover the missing contact coefficient by smooth tests. With an input small-pair upper bound of order alpha, the spherical remainder has order (inner / outer)^(2-xi+alpha). For velocity, the difference between normalized outer-weighted inner flux and outer-weighted dissipation is bounded by C times (lambda^h + epsilon lambda^(2h-2)), where lambda is the scale ratio, epsilon the inverse outer Reynolds number, and h the velocity increment bound exponent. Under the stated uniform moment bounds, convergence of fixed-ratio tilted tests identifies a joint-limit signed fusion coefficient, including possible cancellation.

Recover the terms missing one point before integrating the radial hierarchy. For velocity, test the local energy balance with a moving outer square and again with a positive envelope of filtered derivatives. This controls the dissipation-filter error without postulating a new mixed dissipation bound.

Neither convergence of the required amplitude-tilted statistics nor a nonzero coefficient is automatic. The result does not give unrestricted pointwise fusion rules or derive the full hierarchy from unweighted symmetry.

## Reading and verification

[Proof](proof.md) · [Velocity estimate](velocity.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with NumPy (tested with Python 3.12.14 and NumPy 2.3.5).

    python3 -I -B check.py

Manufactured examples check the scalar extraction with and without cancellation and the signs of the velocity balance, including pressure and the time-dependent outer test. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2431) · [Hidden symmetry and scalar fusion](https://arxiv.org/abs/2402.04198) · [Continuum measurements](https://arxiv.org/abs/2504.11616) · [Kraichnan fusion](https://arxiv.org/abs/chao-dyn/9907017) · [Velocity bridge relations](https://arxiv.org/pdf/chao-dyn/9607006) · [Coarse-grained balances](https://arxiv.org/abs/1710.05205)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The technical selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.
