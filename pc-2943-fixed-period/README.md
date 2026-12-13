# Heat diffusion with a small fixed period of deterministic forcing

[PC-2943](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2943) · Denis Titov · Independent researcher · AI-assisted research

**Proposed full written solution for the mean profile.** In a pinned planar chain driven by a product of smooth expanding maps, a sufficiently short forcing period can be held constant as the ring grows. The expected empirical energy converges to the heat equation with a finite positive diffusivity. The paper gives an operator formula at fixed period, and identifies its small-period limit. It makes no claim of convergence in probability at fixed period.

## Reading order

1. [Theorem and fixed-period argument](proof.md). Equations (11)–(15) keep the dependence on the period, pass to infinite size and allow nonstationary phase densities.
2. [Energy coordinates and modes](modes.md). Sections 1, 3 and 4 give the energy test, uniform inverse and leading coefficient.
3. [Phase transfer](transfer.md). Sections 1 and 2 give the moving product coordinates and uniform estimates. Section 3 explains why a direct small-period comparison is useful for a different question.

The two appendices and the basic mode check are shared with the companion study on PC-2944. The claims differ. PC-2944 treats fluctuations but the deterministic period there tends to zero.

## Scientific context

- [Canestrari, Liverani and Olla, Heat equation from a deterministic dynamics](https://doi.org/10.1007/s00222-026-01429-1), [arXiv version](https://arxiv.org/abs/2310.13338). Theorem 2.7 proves a mean limit in a joint scaling. Section 2.1 motivates the fixed-period question. Their Appendix A supplies the one-site spectral estimate. Their equation (2.14) checks the leading diffusivity.
- [Kang and Schenker, Sections 3.1–3.2](https://arxiv.org/pdf/0808.2784). Enlarging a density matrix to include the environment and Fourier transforming simultaneous translations has precedent in diffusion for a Markov random potential. Here the fast drive is deterministic, and the proof uses density transfer for expanding maps, a fixed-degree norm on product densities, and an exact corrected row on finite rings.
- [Komorowski, Olla and Simon](https://arxiv.org/abs/2609.11229) study energy profiles with random velocity flips and additional moment hypotheses. Their stochastic law of large numbers does not supply this fixed-period mean limit.

## Reproduction and scope

From this directory with Python 3 and NumPy (tested with NumPy 2.3.5), then in a Lean 4.35.0 project with the Mathlib revision in [the report](lean-report.json), run

~~~
python3 -IB modes_check.py
python3 -IB twist.py
python3 -IB memory.py
lake env lean Reduction.lean
~~~

- [Position versus relative generators](modes_check.py) and [output](modes-output.txt). The curvature check uses two centered finite differences and extrapolation.
- [Translation of active phase labels](twist.py) and [output](twist-output.txt). The three factors tested are the mechanical operator, the magnetic multiplier and the product phase transfer.
- [Finite memory calculation](memory.py) and [output](memory-output.txt). This test keeps a nonzero one-step correlation for doubling. It uses a phase truncation for the experiment. The proof uses no truncation of the actual force.
- [Five supplementary Lean lemmas](Reduction.lean) check two elimination identities, two dispersion identities or inequalities and a recurrence estimate.

The analytic proof needs mathematical review. The local checks cover individual identities and finite models. There is no full Lean formalization or official score. See the [work log](log.md) and [technical trace](trace.jsonl).
