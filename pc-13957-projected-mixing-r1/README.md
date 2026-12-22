# PC-13957 · Oscillations and projected mixing

Read [the revised proof](proof.md) and [scope and checks](review.md). Sections 4.1–4.2 quantify leakage. Section 5 separates that statement from the thermal matrix element. This submission is partial.

Run `python3 -I -B check.py` with Python 3.9 or later and assertions enabled. The standard library is sufficient. Compare the [output](checks.txt), allowing floating-point rounding. The program checks the full twelve-site ring, the local identity through 600 sites by counting, and rational constants. There is no official automatic verdict.

[Revision record](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)
