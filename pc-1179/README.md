# PC-1179 · Sparse 0/1 uptake with probability mu/M and a random empty input (partial result, dense half threshold open)

Partial result for independent zero-or-one entries with probability $\mu/M$. In the dense source regime both the limiting law and the question of when $S^*/M$ exceeds one half remain open.

 For the independent Bernoulli entries of size one and probability $\mu/M$ in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001179/), the survivor fraction has no deterministic limit in probability. This holds throughout the specified relaxation regime, for the whole range of exchange fractions. There is consequently no deterministic limiting fraction above one half.

The input has no user with limiting probability $\exp(-a\mu)$, where $a=\lim S/M$. That event forces extinction. On the complementary event, with conditional probability tending to one, at least a fixed positive fraction persists. The proof uses the constraint on the supplied concentration and counts rows with exclusive access to a fixed number of unsupplied columns. It includes a persistence argument for the same equations without a relaxation hypothesis.

The probability of exceeding half can change substantially with exchange. For the fixed example of Theorem 2, it tends to zero at low exchange and to $1-e^{-2}$ at homogeneous exchange. This concerns probabilities across samples. We do not identify a conditional limit after discarding empty-input samples or prove relaxation of the full model.

## Files

- [Proof](proof.md) — Sections 1–3 and 5 give the answer for steady states. Section 4 proves persistence directly. Section 6 proves the probability comparison and Section 7 compares the sources.
- [Internal audit](review.md) — a second argument, attempts at counterexamples and scope.
- [Exact enumeration](check.py), [expected output](checks.txt) and [rational inequalities](crosscheck.py).
- [Work log](log.md), [selected technical events in UTC](trace.jsonl) and [checksums](SHA256SUMS).

## Reproduction

Run in this directory with Python 3.9 or newer, standard library only.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The first output should match [checks.txt](checks.txt). The second ends in PASS. The proof is analytic. These are supplementary checks and the problem is designated for expert verification.

## Sources

[Mehta and Marsland](https://arxiv.org/abs/2110.04965) and [Cui, Marsland and Mehta](https://arxiv.org/abs/1911.02595) give the physical and mathematical context. A related [weak-disorder problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/213) has different hypotheses. No external theorem about the limiting fraction is assumed.
