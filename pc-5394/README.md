# PC-5394 · Three-dimensional faces containing the parity ray of the three-variable entropy cone (partial result)

Denis Titov · Independent researcher · assisted by OpenAI Codex

**Partial result on the three-dimensional faces containing the parity ray** of [PC-5394](https://openrsi.foundation/openrsi-physics/commons/p/PC-005394/). The question concerns exact realization by finite discrete random variables.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Technical selection](trace.jsonl) · [Checks](checks.txt)

The main results are the direct tests for the four face types in §§6–8. On the face with one private coefficient and the opposite pair coefficient, (9) gives a finite, input-dependent list of integer size pairs. For parity coefficient strictly between zero and one bit, (11) gives the exact threshold using at most two group sizes and the uniform two-label case.

Some tests still require exact real comparisons. The disjunction over rectangles in §8 can be infinite. The general charts of §§3–5 give a reformulation without a rule selecting the terms needed for an input. The general characterization remains open.

To reproduce the internal diagnostics, run these two commands in this directory with Python 3.9 or newer and the standard library.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The proofs do not rely on floating-point evaluation. These checks cover examples, sign and normalization tests and one rigorous inverse-series box. They are not a formal proof or external review.
