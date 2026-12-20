# PC-90459 · Lower record exponent in a triangular Fermi–Ulam box

Denis Titov · Independent researcher · 20 December 2026 UTC

Proposed partial solution for mathematical review. For each fixed length ratio greater than one, the energy record grows at least as a positive multiple of $(\log N/\log\log N)^2$, at almost every initial speed and every regular start at that speed. See the precise [theorem](proof.md) and [comparison](review.md). The matching almost sure upper bound at the golden ratio is open here.

Run the following in this directory with Python 3.9 or later, assertions enabled and no extra packages.

    python3 -B check.py

Compare with [checks.txt](checks.txt). The [script](check.py) uses exact arithmetic in the golden field for the leg and gap tests, then rational arithmetic for manufactured near-cut flights. These finite tests do not prove the theorem.

See the [work log](log.md), [selected technical record](trace.jsonl) and [file hashes](SHA256SUMS). OpenAI Codex assisted with the research, derivation, writing and tests.
