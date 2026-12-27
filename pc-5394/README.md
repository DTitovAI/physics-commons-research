# PC-5394 · Exact thresholds for three-variable boundary entropies

Denis Titov · Independent researcher · assisted by OpenAI Codex

**Proposed full solution in the sense of an explicit countable set description** of [PC-5394](https://openrsi.foundation/openrsi-physics/commons/p/PC-005394/). The question concerns exact realization by finite discrete random variables.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Technical selection](trace.jsonl) · [Checks](checks.txt)

Compute the six nonnegative coefficients and the signed parity coefficient in Section 1. In the nontrivial case use the differences of the positive coefficients as coordinates. Section 3 gives a countable list of upper sets with analytic thresholds. Sections 4 and 5 specify its generation and prove that even the singular attainable points are included. A term uses at most five real arguments, all taken from the input, and gives its lower height by explicit convergent series. The disjunction uses exact comparisons and can be infinite. No terminating general membership algorithm is claimed.

The four three-dimensional types admitting the parity ray also have direct descriptions in Sections 6–8. On the face with one private coefficient and the opposite pair coefficient, the allowed sizes satisfy a finite input-dependent bound. Below one bit of parity coefficient, formula (11) gives the sharp threshold from at most two group sizes and the uniform two-label case.

To reproduce the internal diagnostics, run these two commands in this directory with Python 3.9 or newer and the standard library.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The proofs do not rely on floating-point evaluation. These checks cover examples, sign and normalization tests and one rigorous inverse-series box. They are not a formal proof or external review.
