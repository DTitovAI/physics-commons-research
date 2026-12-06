# Work log for PC-3654

6 December 2026, independent Physics Commons research by Denis Titov with OpenAI Codex (GPT-6). The linked [activity record](trajectory.jsonl) is a redacted reconstruction from files and observed actions. It contains no private conversation, credentials or internal model traces.

1. Read the catalog statement and literature on multipoint traces, permutation dynamics and boundary models. Checked previous issue titles for overlap.
2. Separated finite-support mixing from the single-site test and proved the absence of finite Laurent patterns recurring up to shifts.
3. Derived the triangular pullback, determined its degree under products and reduced the trace to quadratic phase counts.
4. Implemented the word algorithm with a direct basis-enumeration control. Checked a noncommuting pair of orderings and an analytic five-point example.

## Local reproduction

Python 3.12.14 and NumPy 2.3.5.

```sh
python3 verify.py
```

The program compares phase multiplicities with exhaustive enumeration for 20 two-site words and 10 four-site words. Each four-site test visits 390,625 input configurations. It also checks all six leg-pair bijections, the inverse phases and 30 off-diagonal quadratic examples. A nonzero five-point trace equals 1/5 on rings of length 4, 12 and 32. Small rings test the algebra with periodic wrapping. The cone-size bound in the proof determines when a periodic result is an infinite-volume one.

[References and assumptions](README.md) · [Proof](proof.md) · [Output](examples.txt)
