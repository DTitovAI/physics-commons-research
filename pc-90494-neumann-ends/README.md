# PC-90494 · Reproduction

[Proof](proof.md) · [Scope and attempted falsifications](review.md) · [Development](log.md) · [Selected records](trace.jsonl)

Run the following from this directory with standard Python 3.9 or later and assertions enabled.

```sh
python3 -B check.py
```

Compare with [checks.txt](checks.txt). [SHA256SUMS](SHA256SUMS) covers the files other than the manifest itself. The exact certificate checks the scalar inequalities of §3 on both closed parameter sectors and the trace constants of §4. [explore.py](explore.py) is an optional preliminary NumPy grid experiment for orthogonal axes. The separate diagnostic sources in the record are optional. The exact certificate is offline and needs no third-party packages. Analytical reductions and the claimed range require mathematical review.
