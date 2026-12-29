# PC-91068 · The remaining quarter-turn array and a latitude-group extension

**Partial result.** At 23 instruments the pole counts two and one with five coherent groups of four are impossible, even with arbitrary azimuths within each group. Combined with the prior exclusions this rules out every rotational order of at least four below 24 instruments. The general range stays 19 to 24.

[Proof](proof.md) · [Tests](tests.md) · [Sources and scope](sources.md) · [Internal review](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)

From this directory use Python 3.9 or later with the standard library. Keep assertions enabled.

```sh
python3 -IB check.py
python3 -IB stress.py
```

Expected results are in [checks.txt](checks.txt) and [stress_output.txt](stress_output.txt). The catalogue specifies expert review.
